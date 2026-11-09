"""Statistical helpers (vectorised where possible).

Replaces Math::CDF, Text::NSP::Measures::2D::Fisher::twotailed and the hand written
statistics found in meRanCall.pl / meRanCompare.pl.
"""

from __future__ import annotations

import math

import numpy as np
from numba import njit
from scipy import stats as _st

Z95 = 1.96
Z95SQ = Z95 * Z95


def wilson_ci95(p: np.ndarray, n: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Wilson score interval (z=1.96), meRanCall.pl:calculateCi95.

    ``p`` is the observed proportion, ``n`` the number of trials. n == 0 yields NaN.
    """
    p = np.asarray(p, dtype=np.float64)
    n = np.asarray(n, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        ic = p + Z95SQ / (2 * n)
        sd = Z95 * np.sqrt((p * (1 - p)) / n + Z95SQ / (4 * n**2))
        nom = 1 + Z95SQ / n
        return (ic - sd) / nom, (ic + sd) / nom


@njit(cache=True)
def _max_false_cs(meth_rate, coverage, meth_nr, error_interval):
    out = np.zeros(meth_nr.shape[0], dtype=np.int64)
    for j in range(meth_nr.shape[0]):
        m = 0
        for i in range(meth_nr[j] + 1):
            corr = (meth_nr[j] - i) / coverage[j]
            if (meth_rate[j] - corr) <= error_interval:
                m = i
            else:
                break
        out[j] = m
    return out


def max_false_cs(meth_rate, coverage, meth_nr, error_interval: float) -> np.ndarray:
    """Maximum number of false C calls within ``error_interval`` (Barturen et al. 2013).

    Exactly mirrors meRanCall.pl:maxFalseCs (same floating point expression).
    """
    return _max_false_cs(
        np.asarray(meth_rate, dtype=np.float64),
        np.asarray(coverage, dtype=np.float64),
        np.asarray(meth_nr, dtype=np.int64),
        float(error_interval),
    )


def binom_sf(k, n, p) -> np.ndarray:
    """P(X > k) for X ~ Bin(n, p); numerically exact replacement of ``1 - pbinom(k, n, p)``."""
    return _st.binom.sf(np.asarray(k), np.asarray(n), np.asarray(p, dtype=np.float64))


def binom_upper(k, n, p) -> np.ndarray:
    """P(X >= k) for X ~ Bin(n, p)."""
    k = np.asarray(k)
    return _st.binom.sf(k - 1, np.asarray(n), np.asarray(p, dtype=np.float64))


@njit(cache=True)
def _lchoose(n, k):
    return math.lgamma(n + 1.0) - math.lgamma(k + 1.0) - math.lgamma(n - k + 1.0)


@njit(cache=True)
def _fisher_two_sided_one(a, b, c, d):
    n1 = a + b
    n2 = c + d
    m1 = a + c
    big_n = n1 + n2
    lo = max(0, m1 - n2)
    hi = min(n1, m1)
    if hi <= lo:
        return 1.0
    denom = _lchoose(big_n, m1)
    lp_obs = _lchoose(n1, a) + _lchoose(n2, m1 - a) - denom
    # relative tolerance as used by R / scipy to treat (near) ties as equal
    thresh = lp_obs + math.log1p(1e-7)
    total = 0.0
    for x in range(lo, hi + 1):
        lp = _lchoose(n1, x) + _lchoose(n2, m1 - x) - denom
        if lp <= thresh:
            total += math.exp(lp)
    return min(1.0, total)


@njit(cache=True)
def _fisher_two_sided(a, b, c, d):
    out = np.empty(a.shape[0], dtype=np.float64)
    for i in range(a.shape[0]):
        out[i] = _fisher_two_sided_one(a[i], b[i], c[i], d[i])
    return out


def fisher_two_sided(a, b, c, d) -> np.ndarray:
    """Two sided Fisher's exact test for 2x2 tables [[a, b], [c, d]] (vectorised)."""
    arrs = [np.atleast_1d(np.asarray(x, dtype=np.int64)) for x in (a, b, c, d)]
    return _fisher_two_sided(*arrs)


def bh_adjust(pvals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Benjamini-Hochberg step-up adjustment.

    Returns ``(order, adjusted)`` where ``order`` sorts the p-values ascending (stable) and
    ``adjusted`` holds the adjusted p-values in that sorted order. Equivalent to the FDRc
    routines of meRanCall.pl / meRanCompare.pl for all records passing the FDR threshold.
    """
    p = np.asarray(pvals, dtype=np.float64)
    m = p.shape[0]
    order = np.argsort(p, kind="stable")
    if m == 0:
        return order, p.copy()
    ranked = p[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    return order, adj


def cmh_test(tables: list[tuple[int, int, int, int]]) -> float:
    """Cochran-Mantel-Haenszel test with continuity correction (meRanCompare.pl:cmhTest).

    ``tables`` is a list of 2x2 tables (a, b, c, d). Returns the chi-square(1) p-value.
    """
    num = 0.0
    den = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 1:
            continue
        num += a - (a + b) * (a + c) / n
        den += (a + b) * (a + c) * (b + d) * (c + d) / (n**3 - n**2)
    if den == 0:
        return float("nan")
    stat = (abs(num) - 0.5) ** 2 / den
    return float(_st.chi2.sf(stat, 1))


def fisher_combine(pvals) -> float:
    """Fisher's method for combining p-values; NaN if any input is NaN."""
    p = np.asarray(pvals, dtype=np.float64)
    if p.size == 0 or np.isnan(p).any():
        return float("nan")
    p = np.where(p == 0, 1e-10, p)
    x = -2.0 * np.log(p).sum()
    return float(_st.chi2.sf(x, 2 * p.size))


# --------------------------------------------------------------------------- replicates (joint analysis)


def bh_full(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values in the order of the input; NaN p-values stay NaN and do
    not count as tests."""
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        order, adj = bh_adjust(p[ok])
        res = np.empty(adj.shape[0])
        res[order] = np.minimum(adj, 1.0)
        out[ok] = res
    return out


def betabin_dispersion(m: np.ndarray, n: np.ndarray, group: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per site overdispersion rho of a beta-binomial model with one mean per group (method of
    moments, Pearson statistic).

    ``m``, ``n``: (sites, replicates) unconverted Cs and C + T counts, ``group``: (replicates,) group
    index. Replicates without coverage are ignored. Var(m_j) = n_j mu (1 - mu) (1 + (n_j - 1) rho).
    Returns the *unclipped* estimate (it can be negative: clipping before the shrinkage would bias the
    prior), the residual degrees of freedom (replicates with coverage - groups) and the mean coverage
    of the replicates; NaN estimate where there is no degree of freedom or no coverage > 1."""
    m = np.asarray(m, dtype=np.float64)
    n = np.asarray(n, dtype=np.float64)
    valid = n > 0
    mu = np.zeros((m.shape[0], int(group.max()) + 1))
    has = np.zeros(mu.shape, dtype=bool)
    for g in range(mu.shape[1]):
        cols = group == g
        nn = (n[:, cols] * valid[:, cols]).sum(axis=1)
        has[:, g] = (valid[:, cols].sum(axis=1) > 0)
        mu[:, g] = np.divide(m[:, cols].sum(axis=1), nn, out=np.zeros(nn.shape), where=nn > 0)
    mu_c = np.clip(mu, 1e-3, 1 - 1e-3)[:, group]  # (sites, replicates)
    with np.errstate(divide="ignore", invalid="ignore"):
        x2 = np.where(valid, (m - n * mu[:, group]) ** 2 / (n * mu_c * (1 - mu_c)), 0.0).sum(axis=1)
    df = valid.sum(axis=1) - has.sum(axis=1)
    nbar = np.divide((n * valid).sum(axis=1), valid.sum(axis=1), out=np.zeros(m.shape[0]), where=valid.any(axis=1))
    rho = np.full(m.shape[0], np.nan)
    ok = (df >= 1) & (nbar > 1)
    rho[ok] = (x2[ok] / df[ok] - 1.0) / (nbar[ok] - 1.0)
    return rho, df, nbar


def shrink_dispersion(rho: np.ndarray, df: np.ndarray, nbar: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Empirical Bayes shrinkage of the per site dispersion estimates towards a common prior
    (normal, estimated over all sites; the idea of DSS / limma). The sampling variance of an estimate
    is ~ 2 (1 + (nbar - 1) rho)^2 / (df (nbar - 1)^2); the posterior mean is the precision weighted mean
    of the estimate and the prior mean. Returns the shrunken rho (clipped to [0, 0.99]), the effective
    degrees of freedom (residual + prior; for the t distribution of the Wald test), the prior mean and
    variance. With fewer than 20 sites with an estimate no shrinkage is done (prior df 0)."""
    ok = ~np.isnan(rho) & (df >= 1) & (nbar > 1)
    if ok.sum() < 20:
        return np.clip(np.where(np.isnan(rho), 0.0, rho), 0.0, 0.99), np.where(df >= 1, df, 0).astype(float), \
            float("nan"), float("nan")
    m0 = float(np.mean(rho[ok]))
    base = 1.0 + (nbar[ok] - 1.0) * max(m0, 0.0)
    s2 = 2.0 * base**2 / (df[ok] * (nbar[ok] - 1.0) ** 2)
    tau2 = max(float(np.var(rho[ok])) - float(np.mean(s2)), 1e-8)
    c = float(np.mean(s2 * df[ok]))  # sampling variance x df
    df0 = min(c / tau2, 200.0)  # prior degrees of freedom
    post = np.full(rho.shape, m0)
    w = tau2 / (tau2 + s2)
    post[ok] = w * rho[ok] + (1 - w) * m0
    return np.clip(post, 0.0, 0.99), np.where(df >= 1, df + df0, df0), m0, tau2


def betabin_wald(m: np.ndarray, n: np.ndarray, group: np.ndarray, rho: np.ndarray,
                 df: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Wald test of the difference of the group means (groups 0 and 1) of a beta-binomial model with the
    per site overdispersion ``rho``: Var(mu_g) = sum_j n_j mu(1-mu)(1 + (n_j-1) rho) / (sum_j n_j)^2.
    The p-value is two sided from a t distribution with ``df`` degrees of freedom per site (normal
    without). Returns the group means, their difference, the standard error, z and p."""
    m = np.asarray(m, dtype=np.float64)
    n = np.asarray(n, dtype=np.float64)
    valid = n > 0
    mus = []
    vars_ = []
    for g in (0, 1):
        cols = group == g
        mg = m[:, cols].sum(axis=1)
        ng = (n[:, cols] * valid[:, cols]).sum(axis=1)
        mu = np.divide(mg, ng, out=np.full(ng.shape, np.nan), where=ng > 0)
        mu_v = (mg + 0.5) / (ng + 1.0)  # pseudo count: no zero variance at 0 or 1
        nj = n[:, cols] * valid[:, cols]
        v = (nj * mu_v[:, None] * (1 - mu_v[:, None]) * (1 + np.maximum(nj - 1, 0) * rho[:, None])).sum(axis=1)
        vars_.append(np.divide(v, ng**2, out=np.full(ng.shape, np.nan), where=ng > 0))
        mus.append(mu)
    diff = mus[0] - mus[1]
    se = np.sqrt(vars_[0] + vars_[1])
    z = np.divide(diff, se, out=np.full(diff.shape, np.nan), where=se > 0)
    if df is None:
        p = 2 * _st.norm.sf(np.abs(z))
    else:
        dfe = np.where(df > 0, df, np.nan)
        p = 2 * _st.t.sf(np.abs(z), dfe)
    return {"mu_a": mus[0], "mu_b": mus[1], "diff": diff, "se": se, "z": z, "p": p}


def independent_filter(p: np.ndarray, stat: np.ndarray, alpha: float,
                       thetas: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """Independent filtering (Bourgon et al. 2010, as in DESeq2): of the sites with a filter statistic
    (the total coverage) above a quantile theta, the one maximising the BH rejections at ``alpha`` is
    used; the others get NaN. Returns the adjusted p-values and the chosen quantile."""
    p = np.asarray(p, dtype=np.float64)
    stat = np.asarray(stat, dtype=np.float64)
    ok = ~np.isnan(p) & ~np.isnan(stat)
    if not ok.any():
        return np.full(p.shape, np.nan), 0.0
    thetas = np.arange(0.0, 0.96, 0.05) if thetas is None else thetas
    best, best_r = 0.0, -1
    for th in thetas:
        cut = np.quantile(stat[ok], th)
        sel = ok & (stat >= cut)
        r = int((bh_full(np.where(sel, p, np.nan)) <= alpha).sum())
        if r > best_r:
            best, best_r = float(th), r
    cut = np.quantile(stat[ok], best)
    return bh_full(np.where(ok & (stat >= cut), p, np.nan)), best


# --------------------------------------------------------------------------- effect sizes (compare)


def newcombe_diff_ci(m1: float, n1: float, m2: float, n2: float) -> tuple[float, float, float]:
    """Difference of two proportions m1/n1 - m2/n2 with the hybrid score interval of Newcombe (1998,
    method 10: Wilson intervals of both proportions). Returns (difference, lower, upper); NaN when a
    proportion has no trials."""
    if n1 <= 0 or n2 <= 0:
        return float("nan"), float("nan"), float("nan")
    p1, p2 = m1 / n1, m2 / n2
    l1, u1 = (float(x) for x in wilson_ci95(np.array(p1), np.array(float(n1))))
    l2, u2 = (float(x) for x in wilson_ci95(np.array(p2), np.array(float(n2))))
    d = p1 - p2
    return d, d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def mh_odds_ratio(tables: list[tuple[int, int, int, int]]) -> tuple[float, float, float]:
    """Mantel-Haenszel common odds ratio of 2x2 tables (a, b, c, d) with the 95 % confidence interval of
    Robins, Breslow and Greenland (1986). Tables without observations are skipped; if the odds ratio is
    0 or infinite 0.5 is added to every cell (Haldane). Returns (OR, lower, upper), NaN without data."""
    t = np.array([x for x in tables if sum(x) > 0], dtype=np.float64)
    if t.size == 0:
        return float("nan"), float("nan"), float("nan")
    for _ in range(2):
        a, b, c, d = t.T
        n = a + b + c + d
        r_i, s_i = a * d / n, b * c / n
        r, s = r_i.sum(), s_i.sum()
        if r > 0 and s > 0:
            break
        t = t + 0.5
    p_i, q_i = (a + d) / n, (b + c) / n
    var = (p_i * r_i).sum() / (2 * r**2) + (p_i * s_i + q_i * r_i).sum() / (2 * r * s) + \
        (q_i * s_i).sum() / (2 * s**2)
    orr = r / s
    se = math.sqrt(var)
    return float(orr), float(orr * math.exp(-Z95 * se)), float(orr * math.exp(Z95 * se))


def breslow_day(tables: list[tuple[int, int, int, int]]) -> float:
    """Breslow-Day test for the homogeneity of the odds ratio over strata (replicates), with Tarone's
    correction; chi-square(k - 1) p-value for k informative tables, NaN for fewer than two."""
    t = np.array([x for x in tables if sum(x) > 0 and (x[0] + x[1]) > 0 and (x[2] + x[3]) > 0 and
                  (x[0] + x[2]) > 0 and (x[1] + x[3]) > 0], dtype=np.float64)
    if t.shape[0] < 2:
        return float("nan")
    orr = mh_odds_ratio([tuple(int(v) for v in x) for x in t])[0]
    if not np.isfinite(orr) or orr <= 0:
        return float("nan")
    a, b, c, d = t.T
    m1, n1, n0 = a + b, a + c, b + d  # row 1 total, column 1 total, column 2 total
    n = a + b + c + d
    ea = np.empty(len(a))
    for i in range(len(a)):  # expected a: (n1 - x)(m1 - x)... solve OR (m1 - x)(n1 - x) = x (n - m1 - n1 + x)
        qa = orr - 1.0
        qb = -(orr * (m1[i] + n1[i]) + (n[i] - m1[i] - n1[i]))
        qc = orr * m1[i] * n1[i]
        if abs(qa) < 1e-12:
            ea[i] = -qc / qb
        else:
            disc = math.sqrt(max(qb * qb - 4 * qa * qc, 0.0))
            roots = [(-qb - disc) / (2 * qa), (-qb + disc) / (2 * qa)]
            lo, hi = max(0.0, m1[i] - n0[i]), min(m1[i], n1[i])
            ea[i] = next((x for x in roots if lo - 1e-9 <= x <= hi + 1e-9), roots[0])
    eb, ec, ed = m1 - ea, n1 - ea, n0 - (m1 - ea)
    with np.errstate(divide="ignore", invalid="ignore"):
        var = 1.0 / (1 / ea + 1 / eb + 1 / ec + 1 / ed)
        x2 = (a - ea) ** 2 * (1 / var)
    ok = np.isfinite(x2)
    if ok.sum() < 2:
        return float("nan")
    stat = x2[ok].sum() - (a[ok] - ea[ok]).sum() ** 2 / var[ok].sum()  # Tarone correction
    return float(_st.chi2.sf(max(stat, 0.0), int(ok.sum()) - 1))
