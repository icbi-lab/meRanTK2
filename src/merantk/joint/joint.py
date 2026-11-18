"""Joint analysis of replicates at a common set of sites.

Input: for every sample the counts at the union of the sites called in any sample
(``merantk call --sites ... --counts-only``) and the group of the sample (design table).

* **Consensus per group** (:func:`consensus`): the counts of the replicates of a group are pooled and
  tested against the pooled background (coverage weighted mean of the non-conversion rate the calls
  used); a site is called if it passes the thresholds, is supported by enough replicates and has an FDR
  below the limit (BH over the tested sites).
* **Differential methylation** (:func:`differential`): beta-binomial model with one mean per group and
  a per site overdispersion (method of moments, shrunken towards a common prior over all sites),
  Wald test, independent filtering on the coverage and BH. Sites of designs without replicates (no
  residual degrees of freedom) are tested with Fisher's exact test on the pooled counts.
"""

from __future__ import annotations

import itertools
import logging
import os
from dataclasses import dataclass, field

import numpy as np

from ..core import stats as st
from ..core.io import ensure_dir
from ..core.report import Report

log = logging.getLogger("merantk.joint")


class JointError(Exception):
    pass


@dataclass
class JointConfig:
    design: str
    out_dir: str = "."
    contrasts: list[tuple[str, str]] = field(default_factory=list)  # empty: all pairs of groups
    # consensus per group
    min_cov: int = 20  # pooled coverage (C + T) of a group
    min_c: int = 3  # pooled unconverted Cs
    min_meth_rate: float = 0.1
    min_cov_rep: int = 5  # a replicate supports a site with at least this coverage ...
    min_meth_rate_rep: float = 0.05  # ... and this methylation rate
    min_rep: int = 2  # supporting replicates (at most the number of replicates of the group)
    fdr: float = 0.05
    non_c_ref: bool = False  # also call sites whose reference base (on the site's strand) is not a C
    default_nonconv: float = 0.01  # background where the counts file has none (no conversion rate)
    # differential methylation
    min_cov_group: int = 10  # pooled coverage required in both groups
    diff_fdr: float = 0.05
    min_diff: float = 0.1  # minimum absolute difference of the methylation rates to be called significant
    independent_filtering: bool = True
    no_plots: bool = False
    gtf: str = ""  # annotation: gene symbols instead of the gene ids in the geneName column
    chr_prefix_gff: str = ""


@dataclass
class Counts:
    samples: list[str]
    groups: list[str]  # group of every sample
    keys: list[tuple[str, int, str]]  # contig, position, strand
    refbase: list[str]
    gene: list[str]
    m: np.ndarray  # (sites, samples) unconverted Cs
    n: np.ndarray  # (sites, samples) C + T
    nonconv: np.ndarray  # (sites, samples) non-conversion rate of the call (NaN: none)


def read_design(path: str) -> list[tuple[str, str, str]]:
    """Design table (tab or comma separated, header): sample, group, counts (path relative to the table)."""
    base = os.path.dirname(os.path.abspath(path))
    rows = []
    with open(path) as fh:
        header = None
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = [x.strip() for x in line.rstrip("\n").replace(",", "\t").split("\t")]
            if header is None:
                header = f
                missing = {"sample", "group", "counts"} - set(f)
                if missing:
                    raise JointError(f"{path}: the header needs the columns sample, group and counts "
                                     f"(missing: {', '.join(sorted(missing))})")
                continue
            r = dict(zip(header, f, strict=False))
            c = r["counts"] if os.path.isabs(r["counts"]) else os.path.join(base, r["counts"])
            rows.append((r["sample"], r["group"], c))
    if not rows:
        raise JointError(f"{path}: no samples")
    if len({r[0] for r in rows}) != len(rows):
        raise JointError(f"{path}: sample names are not unique")
    return rows


def read_counts(design: list[tuple[str, str, str]]) -> Counts:
    """Counts of all samples on the union of their sites (missing sites count 0)."""
    tables = []
    for _name, _g, path in design:
        d: dict[tuple[str, int, str], tuple[str, str, int, int, float]] = {}
        with open(path) as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
            ix = {h: i for i, h in enumerate(hdr)}
            for col in ("SeqID", "refPos", "refStrand", "C_count", "coverage"):
                if col not in ix:
                    raise JointError(f"{path}: column {col} not found (counts file of 'merantk call --counts-only'?)")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                cr = float(f[ix["CR"]]) if "CR" in ix and f[ix["CR"]] not in ("", "nan", "NaN") else float("nan")
                d[(f[ix["SeqID"]], int(f[ix["refPos"]]), f[ix["refStrand"]])] = (
                    f[ix["refBase"]] if "refBase" in ix else "N", f[ix["geneName"]] if "geneName" in ix else "-",
                    int(f[ix["C_count"]]), int(f[ix["coverage"]]), cr)
        tables.append(d)
    rank: dict[str, int] = {}
    for d in tables:
        for k in d:
            rank.setdefault(k[0], len(rank))
    keys = sorted({k for d in tables for k in d}, key=lambda k: (rank[k[0]], k[1], k[2]))
    S, J = len(keys), len(design)
    m = np.zeros((S, J), np.int64)
    n = np.zeros((S, J), np.int64)
    q = np.full((S, J), np.nan)
    refbase = ["N"] * S
    gene = ["-"] * S
    for j, d in enumerate(tables):
        for i, k in enumerate(keys):
            v = d.get(k)
            if v is None:
                continue
            if refbase[i] == "N":
                refbase[i] = v[0]
            if gene[i] == "-":
                gene[i] = v[1]
            m[i, j], n[i, j] = v[2], v[3]
            if v[4] > 0:  # CR -1: no conversion rate
                q[i, j] = 1.0 - v[4]
    return Counts([d[0] for d in design], [d[1] for d in design], keys, refbase, gene, m, n, q)


def _fmt(v: float, nd: int = 4) -> str:
    return "NA" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.{nd}g}"


def consensus(c: Counts, group: str, cfg: JointConfig) -> dict[str, np.ndarray]:
    """Pooled test and call of one group; returns arrays over the sites."""
    cols = [j for j, g in enumerate(c.groups) if g == group]
    m = c.m[:, cols]
    n = c.n[:, cols]
    M = m.sum(axis=1)
    N = n.sum(axis=1)
    q = np.where(np.isnan(c.nonconv[:, cols]), cfg.default_nonconv, c.nonconv[:, cols])
    bg = np.divide((n * q).sum(axis=1), N, out=np.full(N.shape, cfg.default_nonconv), where=N > 0)
    bg = np.clip(bg, 1e-6, 1 - 1e-6)
    rate = np.divide(M, N, out=np.zeros(N.shape), where=N > 0)
    rep_cov = (n >= cfg.min_cov_rep).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        rrate = np.where(n > 0, m / np.where(n > 0, n, 1), 0.0)
    rep_sup = ((n >= cfg.min_cov_rep) & (rrate >= cfg.min_meth_rate_rep) & (m >= 1)).sum(axis=1)
    tested = (cfg.min_cov <= N) & (cfg.min_c <= M) & (rate >= cfg.min_meth_rate)
    ref_c = ref_is_c(c)
    if not cfg.non_c_ref:
        tested &= ref_c
    p = np.full(N.shape, np.nan)
    p[tested] = st.binom_upper(M[tested], N[tested], bg[tested])
    padj = st.bh_full(p)
    need = min(cfg.min_rep, len(cols))
    called = tested & (padj <= cfg.fdr) & (rep_sup >= need)
    return {"cols": np.asarray(cols), "M": M, "N": N, "rate": rate, "bg": bg, "rep_cov": rep_cov,
            "rep_sup": rep_sup, "p": p, "padj": padj, "called": called, "tested": tested, "ref_c": ref_c}


def ref_is_c(c: Counts) -> np.ndarray:
    """Sites whose reference base on their strand is a C (or unknown: counts without a refBase column).
    At any other base (call state MV, mostly a reference T read as C) an unconverted C is not evidence of
    m5C: a variant, or a sequencing error that turns a converted T into a C."""
    return np.array([b.upper() in ("C", "N") for b in c.refbase], bool)


def gene_symbols(c: Counts, cfg: JointConfig) -> None:
    """Replace the gene ids of the sites by the gene symbols of the annotation (the gene overlapping the site on
    its strand; the id stays where the annotation has no symbol)."""
    from ..annotate.classify import read_gene_model

    model = read_gene_model(cfg.gtf, cfg.chr_prefix_gff)
    for i, (contig, pos, strand) in enumerate(c.keys):
        _gid, name, _typ, _reg, _m = model.classify(contig, pos, strand)
        if name and name not in ("-", ".", "NA"):
            c.gene[i] = name


def write_consensus(c: Counts, group: str, r: dict, cfg: JointConfig) -> str:
    path = os.path.join(cfg.out_dir, f"consensus_{group}.tsv")
    names = [c.samples[j] for j in r["cols"]]
    with open(path, "w") as fh:
        hdr = ["SeqID", "refPos", "refStrand", "refBase", "geneName", "cov", "C_count", "methRate", "nonconvRate",
               "reps_covered", "reps_supporting", "p-value", "p-value_adj", "called"]
        hdr += [f"{n}.C" for n in names] + [f"{n}.cov" for n in names]
        fh.write("#" + "\t".join(hdr) + "\n")
        for i, (contig, pos, strand) in enumerate(c.keys):
            if r["N"][i] == 0:
                continue
            row = [contig, str(pos), strand, c.refbase[i], c.gene[i], str(int(r["N"][i])), str(int(r["M"][i])),
                   f"{r['rate'][i]:.3f}", _fmt(r["bg"][i]), str(int(r["rep_cov"][i])), str(int(r["rep_sup"][i])),
                   _fmt(r["p"][i]), _fmt(r["padj"][i]), "1" if r["called"][i] else "0"]
            row += [str(int(c.m[i, j])) for j in r["cols"]] + [str(int(c.n[i, j])) for j in r["cols"]]
            fh.write("\t".join(row) + "\n")
    return path


def differential(c: Counts, a: str, b: str, cfg: JointConfig) -> dict:
    """Differential methylation of group ``a`` vs ``b`` (``diff`` = methylation rate of a minus b)."""
    ca = [j for j, g in enumerate(c.groups) if g == a]
    cb = [j for j, g in enumerate(c.groups) if g == b]
    cols = ca + cb
    group = np.array([0] * len(ca) + [1] * len(cb))
    m = c.m[:, cols]
    n = c.n[:, cols]
    na = n[:, : len(ca)].sum(axis=1)
    nb = n[:, len(ca):].sum(axis=1)
    keep = (na >= cfg.min_cov_group) & (nb >= cfg.min_cov_group) & (m.sum(axis=1) >= 1)
    mk, nk = m[keep], n[keep]
    res: dict = {"keep": keep, "cols": cols, "ca": ca, "cb": cb}
    if not keep.any():
        res.update(p=np.zeros(0), padj=np.zeros(0), diff=np.zeros(0), mu_a=np.zeros(0), mu_b=np.zeros(0),
                   rho=np.zeros(0), df=np.zeros(0), method=[], theta=0.0, prior=(float("nan"), float("nan")))
        return res
    rho_raw, df, nbar = st.betabin_dispersion(mk, nk, group)
    rho, dfe, m0, tau2 = st.shrink_dispersion(rho_raw, df, nbar)
    w = st.betabin_wald(mk, nk, group, rho, dfe)
    p = w["p"].copy()
    method = np.array(["betabinomial"] * p.shape[0], dtype=object)
    nodf = df < 1  # no replicates to estimate the dispersion: pooled Fisher's exact test
    if nodf.any():
        ma = mk[nodf][:, group == 0].sum(axis=1)
        mb = mk[nodf][:, group == 1].sum(axis=1)
        nna = nk[nodf][:, group == 0].sum(axis=1)
        nnb = nk[nodf][:, group == 1].sum(axis=1)
        p[nodf] = st.fisher_two_sided(ma, nna - ma, mb, nnb - mb)
        method[nodf] = "fisher"
    total = nk.sum(axis=1)
    if cfg.independent_filtering:
        padj, theta = st.independent_filter(p, total, cfg.diff_fdr)
    else:
        padj, theta = st.bh_full(p), 0.0
    res.update(p=p, padj=padj, diff=w["diff"], mu_a=w["mu_a"], mu_b=w["mu_b"], rho=rho, df=dfe, method=method,
               theta=theta, prior=(m0, tau2), total=total, m=mk, n=nk)
    return res


def write_differential(c: Counts, a: str, b: str, r: dict, cfg: JointConfig) -> str:
    path = os.path.join(cfg.out_dir, f"diff_{a}_vs_{b}.tsv")
    idx = np.flatnonzero(r["keep"])
    names = [c.samples[j] for j in r["cols"]]
    with open(path, "w") as fh:
        hdr = ["SeqID", "refPos", "refStrand", "refBase", "geneName", f"cov.{a}", f"C.{a}", f"methRate.{a}",
               f"cov.{b}", f"C.{b}", f"methRate.{b}", "diff", "log2FC", "dispersion", "df", "p-value",
               "p-value_adj", "method", "significant"] + [f"{n}.methRate" for n in names]
        fh.write("#" + "\t".join(hdr) + "\n")
        na = len(r["ca"])
        order = np.argsort(np.where(np.isnan(r["p"]), 2.0, r["p"]), kind="stable") if r["p"].size else []
        for k in order:
            i = idx[k]
            ma, mb = r["m"][k, :na].sum(), r["m"][k, na:].sum()
            nna, nnb = r["n"][k, :na].sum(), r["n"][k, na:].sum()
            lfc = np.log2((r["mu_a"][k] + 0.01) / (r["mu_b"][k] + 0.01))
            sig = (not np.isnan(r["padj"][k])) and r["padj"][k] <= cfg.diff_fdr and abs(r["diff"][k]) >= cfg.min_diff
            rates = [f"{r['m'][k, j] / r['n'][k, j]:.3f}" if r["n"][k, j] > 0 else "NA" for j in range(len(names))]
            contig, pos, strand = c.keys[i]
            fh.write("\t".join([contig, str(pos), strand, c.refbase[i], c.gene[i], str(int(nna)), str(int(ma)),
                                f"{r['mu_a'][k]:.3f}", str(int(nnb)), str(int(mb)), f"{r['mu_b'][k]:.3f}",
                                f"{r['diff'][k]:.3f}", f"{lfc:.3f}", _fmt(r["rho"][k]), _fmt(r["df"][k], 3),
                                _fmt(r["p"][k]), _fmt(r["padj"][k]), str(r["method"][k]), "1" if sig else "0"]
                               + rates) + "\n")
    return path


def plot_differential(a: str, b: str, r: dict, cfg: JointConfig, genes: list[str] | None = None) -> str | None:
    from ..core import diffplots as D
    from ..core import plots as P

    plt = P.pyplot()
    if plt is None or not r["p"].size:
        return None
    fig, ax = P.figure(plt, [["volcano", "ma"]], f"Differential methylation: {a} vs {b}", (11, 4.4), [1])
    sig = (~np.isnan(r["padj"])) & (r["padj"] <= cfg.diff_fdr) & (np.abs(r["diff"]) >= cfg.min_diff)
    ok = ~np.isnan(r["p"])
    groups = D.significance_groups(ok, sig, r["diff"], f"FDR {cfg.diff_fdr:g}, |diff| >= {cfg.min_diff:g}",
                                   (a, b))
    lab = D.pick_labels(genes, sig, r["p"])
    crit = f"significant: FDR {cfg.diff_fdr:g}, |diff| >= {cfg.min_diff:g}"
    D.volcano(ax["volcano"], r["diff"], r["p"], groups, a, b, lab, crit)
    D.diff_vs_cov(ax["ma"], r["diff"], r["total"], groups, a, b, lab, crit)
    return P.save(fig, os.path.join(cfg.out_dir, f"diff_{a}_vs_{b}.png"))


def run_joint(cfg: JointConfig, out=None) -> dict:
    import sys

    out = out or sys.stdout
    ensure_dir(cfg.out_dir)
    design = read_design(cfg.design)
    c = read_counts(design)
    if cfg.gtf:
        gene_symbols(c, cfg)
    groups = list(dict.fromkeys(c.groups))
    sizes = {g: c.groups.count(g) for g in groups}
    rep = Report("merantk joint summary")
    rep.section("Input")
    rep.add("samples", len(c.samples))
    rep.add("sites (union)", len(c.keys))
    for g in groups:
        rep.add(f"group {g}: replicates", sizes[g])
    files: dict[str, str] = {}
    rep.section("Consensus calls per group")
    for g in groups:
        r = consensus(c, g, cfg)
        files[f"consensus_{g}"] = write_consensus(c, g, r, cfg)
        rep.add(f"{g}: sites covered", int((r["N"] > 0).sum()))
        if not cfg.non_c_ref:
            rep.add(f"{g}: not tested, reference base not C", int(((r["N"] > 0) & ~r["ref_c"]).sum()),
                    int((r["N"] > 0).sum()) or None, 1)
        rep.add(f"{g}: tested (>= {cfg.min_cov} reads, >= {cfg.min_c} Cs, rate >= {cfg.min_meth_rate:g})",
                int(r["tested"].sum()), int((r["N"] > 0).sum()) or None, 1)
        rep.add(f"{g}: called (FDR {cfg.fdr:g}, >= {min(cfg.min_rep, sizes[g])} supporting replicates)",
                int(r["called"].sum()), int(r["tested"].sum()) or None, 1)
    pairs = cfg.contrasts or list(itertools.combinations(groups, 2))
    hist: dict[str, list] = {}
    for a, b in pairs:
        if a not in sizes or b not in sizes:
            raise JointError(f"contrast {a} vs {b}: group not in the design ({', '.join(groups)})")
        r = differential(c, a, b, cfg)
        files[f"diff_{a}_vs_{b}"] = write_differential(c, a, b, r, cfg)
        sig = (~np.isnan(r["padj"])) & (r["padj"] <= cfg.diff_fdr) & (np.abs(r["diff"]) >= cfg.min_diff) \
            if r["p"].size else np.zeros(0, bool)
        rep.section(f"Differential methylation {a} vs {b}")
        rep.add("sites tested", int(r["p"].size))
        if r["p"].size:
            rep.add("beta-binomial / Fisher", f"{int((np.asarray(r['method']) == 'betabinomial').sum()):,} / "
                    f"{int((np.asarray(r['method']) == 'fisher').sum()):,}")
            rep.add("independent filtering: coverage quantile", float(r["theta"]))
            rep.add(f"significant (FDR {cfg.diff_fdr:g}, |diff| >= {cfg.min_diff:g})", int(sig.sum()),
                    int(r["p"].size), 1)
            rep.add(f"higher in {a}", int((sig & (r["diff"] > 0)).sum()), int(sig.sum()) or None, 2)
            rep.add(f"higher in {b}", int((sig & (r["diff"] < 0)).sum()), int(sig.sum()) or None, 2)
            if not np.isnan(r["prior"][0]):
                rep.add("median dispersion (shrunken)", float(np.median(r["rho"])))
            hist[f"diff_{a}_vs_{b}"] = [(f"{x:.2f}", int(v)) for x, v in zip(
                np.linspace(-1, 0.9, 20), np.histogram(r["diff"][~np.isnan(r["diff"])], np.linspace(-1, 1, 21))[0],
                strict=True)]
        if not cfg.no_plots:
            png = plot_differential(a, b, r, cfg, [c.gene[i] for i in np.flatnonzero(r["keep"])])
            if png:
                files[f"diff_{a}_vs_{b}_plot"] = png
    files["stats"] = rep.write_tsv(os.path.join(cfg.out_dir, "joint_stats.tsv"))
    if hist:
        from ..core import plots as P

        files["hist"] = P.write_hist(os.path.join(cfg.out_dir, "joint_hist.tsv"), hist)
    print(rep.text(), file=out)
    return {"files": files, "summary": rep.rows}
