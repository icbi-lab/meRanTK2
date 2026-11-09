"""Extended comparison of two conditions (``merantk compare``): every site of the union of the call
tables is tested, with effect sizes, confidence intervals, replicate agreement, FDR control over all
tests (no p-value prefilter), a summary table and plots.

The legacy meRanCompare outputs are written by :mod:`.compare` and are not changed. With the counts
tables of ``merantk call --sites <union> --counts-only`` for every sample, a site that was called in
one condition gets its real counts in the other one: it is told apart whether it was not covered
there (``uncovered_in_<X>``) or covered but not called (``gained_in_<Y>``), and it is tested."""

from __future__ import annotations

import logging
import math
import os

import numpy as np

from ..core import plots as P
from ..core import stats as st
from ..core.report import Report

log = logging.getLogger("merantk.compare")

PSEUDO = 0.01  # pseudo rate of the log2 fold change


def read_counts(path: str, counts: bool) -> dict[tuple[str, int, str], tuple[int, int]]:
    """site -> (C_count, cov) of a meRanCall result or ``--counts-only`` table."""
    out: dict[tuple[str, int, str], tuple[int, int]] = {}
    ic, ik = 5, 4
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                h = line[1:].rstrip("\n").split("\t")
                if "C_count" in h and "cov" in h:
                    ic, ik = h.index("C_count"), h.index("cov")
                continue
            if not line.strip() or line.startswith("No significant"):
                continue
            f = line.rstrip("\n").split("\t")
            out[(f[0], int(f[1]), f[2])] = (int(f[ic]), int(f[ik]))
    return out


def _mean(x: list[float]) -> float:
    return float(np.mean(x)) if x else float("nan")


def build_sites(cfg, names: list[str]) -> list[dict]:
    """One record per site of the union of the calls: counts per sample, number of samples calling it
    in each condition, class."""
    files = cfg.files_a + cfg.files_b
    ca = cfg.counts_a or []
    cb = cfg.counts_b or []
    have_counts = bool(ca and cb)
    if have_counts and (len(ca) != len(cfg.files_a) or len(cb) != len(cfg.files_b)):
        raise ValueError("number of counts tables does not match the number of call files")
    calls = [read_counts(f, False) for f in files]
    cnts = [read_counts(f, True) for f in (ca + cb)] if have_counts else calls
    na = len(cfg.files_a)
    no_rep = len(files) == 2
    min_rep = 1 if no_rep else cfg.min_rep
    keys = sorted(set().union(*[c.keys() for c in calls]))
    sites = []
    for key in keys:
        m = [c.get(key, (0, 0))[0] for c in cnts]
        n = [c.get(key, (0, 0))[1] for c in cnts]
        called = [key in c for c in calls]
        cal_a, cal_b = sum(called[:na]), sum(called[na:])
        cov_a = sum(1 for x in n[:na] if x >= cfg.min_cov)
        cov_b = sum(1 for x in n[na:] if x >= cfg.min_cov)
        if cal_a and cal_b:
            cls = "shared"
        elif cal_a >= min_rep:
            cls = "gained_in_A" if cov_b >= min_rep else "uncovered_in_B"
        elif cal_b >= min_rep:
            cls = "gained_in_B" if cov_a >= min_rep else "uncovered_in_A"
        else:
            cls = "low_support"
        if not have_counts and cls in ("gained_in_A", "gained_in_B", "uncovered_in_A", "uncovered_in_B"):
            cls = "unique_to_A" if cal_a else "unique_to_B"
        sites.append({"key": key, "m": m, "n": n, "class": cls})
    return sites


def test_site(s: dict, na: int, no_rep: bool) -> dict | None:
    """Statistics of one site, None if a condition has no coverage at all."""
    m, n = s["m"], s["n"]
    ma, mb, ta, tb = m[:na], m[na:], n[:na], n[na:]
    if sum(ta) == 0 or sum(tb) == 0:
        return None
    tables = []
    for r in range(max(len(ma), len(mb))):
        t = (ma[r] if r < len(ma) else 0, (ta[r] - ma[r]) if r < len(ma) else 0,
             mb[r] if r < len(mb) else 0, (tb[r] - mb[r]) if r < len(mb) else 0)
        if sum(t) > 0:
            tables.append(t)
    pa, pb = sum(ma) / sum(ta), sum(mb) / sum(tb)
    delta, lo, hi = st.newcombe_diff_ci(sum(ma), sum(ta), sum(mb), sum(tb))
    orr, olo, ohi = st.mh_odds_ratio(tables)
    if no_rep:
        pv = float(st.fisher_two_sided(*[[x] for x in tables[0]])[0])
        bd = float("nan")
    else:
        pv = st.cmh_test(tables)
        bd = st.breslow_day(tables)
    sign = (delta > 0) - (delta < 0)
    agree = pairs = 0
    for r in range(min(len(ma), len(mb))):
        if ta[r] > 0 and tb[r] > 0:
            pairs += 1
            d = ma[r] / ta[r] - mb[r] / tb[r]
            agree += sign != 0 and ((d > 0) - (d < 0)) == sign
    return {"rate_a": pa, "rate_b": pb, "delta": delta, "lo": lo, "hi": hi, "p": pv, "bd": bd,
            "log2or": math.log2(orr) if orr > 0 and np.isfinite(orr) else float("nan"),
            "olo": math.log2(olo) if olo > 0 else float("nan"), "ohi": math.log2(ohi) if np.isfinite(ohi) and ohi > 0
            else float("nan"),
            "log2fc": math.log2((pa + PSEUDO) / (pb + PSEUDO)), "agree": agree, "pairs": pairs,
            "cov": (sum(ta) + sum(tb)) / max(len(ta) + len(tb), 1)}


def _f(v: float, nd: int = 4) -> str:
    return "NaN" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.{nd}g}" if nd else str(v)


def run_extended(cfg, no_rep: bool) -> dict:
    files = cfg.files_a + cfg.files_b
    na = len(cfg.files_a)
    # file names without extension (and without the "_FDR_0.01" of the call tables)
    sample_names = [os.path.basename(f).split(".")[0].removesuffix("_FDR_0") for f in files]
    if len(set(sample_names)) != len(sample_names):
        sample_names = [f"{cfg.name_a}_{i + 1}" for i in range(na)] + [f"{cfg.name_b}_{i + 1}"
                                                                        for i in range(len(cfg.files_b))]
    sites = build_sites(cfg, sample_names)
    res = [test_site(s, na, no_rep) for s in sites]
    p = np.array([r["p"] if r else np.nan for r in res])
    cov = np.array([r["cov"] if r else np.nan for r in res])
    delta = np.array([r["delta"] if r else np.nan for r in res])
    if cfg.indep_filter and np.isfinite(p).sum() > 20:
        padj, theta = st.independent_filter(p, cov, cfg.fdr)
    else:
        padj, theta = st.bh_full(p), 0.0
    log2fc = np.array([r["log2fc"] if r else np.nan for r in res])
    min_l2 = math.log2(cfg.min_fc) if cfg.min_fc else 0.0
    sig = (~np.isnan(padj)) & (padj <= cfg.fdr) & (np.abs(delta) >= cfg.min_delta) & (np.abs(log2fc) >= min_l2)

    model = None
    if cfg.gtf:
        from ..annotate.classify import read_gene_model
        model = read_gene_model(cfg.gtf, cfg.chr_prefix_gff)
    ann = []
    for s in sites:
        if model:
            c, pos, strand = s["key"]
            _gid, name, typ, reg, _m = model.classify(cfg.chr_prefix + c, pos, strand)
            ann.append((name, typ, reg))

    os.makedirs(cfg.out_dir, exist_ok=True)
    tag = f"{cfg.name_a}_vs_{cfg.name_b}"
    out_tsv = os.path.join(cfg.out_dir, f"compare_{tag}.tsv")
    hdr = ["#SeqID", "refPos", "refStrand", "class"] + (["gene_name", "gene_type", "region"] if model else []) + [
        f"rate_{cfg.name_a}", f"rate_{cfg.name_b}", "delta", "delta_ci_lower", "delta_ci_upper", "log2(mRate-FC)",
        "log2(MH-OR)", "log2(MH-OR)_ci_lower", "log2(MH-OR)_ci_upper", "p-value", "breslow_day_p", "rep_agree",
        "rep_pairs", "padj", "significant", "direction"]
    for sn in sample_names:
        hdr += [f"{sn}_C", f"{sn}_cov", f"{sn}_rate"]
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for i, (s, r) in enumerate(zip(sites, res, strict=True)):
            c, pos, strand = s["key"]
            row = [c, str(pos), strand, s["class"]] + (list(ann[i]) if model else [])
            if r is None:
                row += ["NaN"] * 14 + ["0", "."]
            else:
                dirn = "." if not sig[i] else ("up" if r["delta"] > 0 else "down")
                row += [_f(r["rate_a"]), _f(r["rate_b"]), _f(r["delta"]), _f(r["lo"]), _f(r["hi"]), _f(r["log2fc"]),
                        _f(r["log2or"]), _f(r["olo"]), _f(r["ohi"]), _f(r["p"]), _f(r["bd"]), str(r["agree"]),
                        str(r["pairs"]), _f(float(padj[i])), "1" if sig[i] else "0", dirn]
            for m_, n_ in zip(s["m"], s["n"], strict=True):
                row += [str(m_), str(n_), _f(m_ / n_) if n_ else "NaN"]
            fh.write("\t".join(row) + "\n")

    # ------------------------------------------------------------------------ summary
    classes = ["shared", "gained_in_A", "gained_in_B", "uncovered_in_A", "uncovered_in_B", "unique_to_A",
               "unique_to_B", "low_support"]
    cls_n = {c: sum(1 for s in sites if s["class"] == c) for c in classes}
    ok = ~np.isnan(p)
    up, down = int((sig & (delta > 0)).sum()), int((sig & (delta < 0)).sum())
    corr = _replicate_corr(sites, sample_names, cfg.min_cov)
    rep = Report(f"merantk compare {cfg.name_a} vs {cfg.name_b}")
    rep.section("Sites")
    rep.add("sites (union of the calls)", len(sites))
    for c in classes:
        if cls_n[c]:
            rep.add(c, cls_n[c], len(sites) or None, 1)
    rep.section("Test")
    rep.add("tested", int(ok.sum()))
    rep.add("independent filtering: coverage quantile", float(theta))
    rep.add(f"significant (FDR {cfg.fdr:g}, |delta| >= {cfg.min_delta:g})", int(sig.sum()))
    rep.add(f"higher in {cfg.name_a}", up, int(sig.sum()) or None, 1)
    rep.add(f"higher in {cfg.name_b}", down, int(sig.sum()) or None, 1)
    if ok.any():
        rep.section("Effect")
        rep.add("median delta of the tested sites", float(np.nanmedian(delta)))
        rep.add(f"mean rate {cfg.name_a}", float(np.nanmean([r["rate_a"] for r in res if r])))
        rep.add(f"mean rate {cfg.name_b}", float(np.nanmean([r["rate_b"] for r in res if r])))
        pr = [r for r in res if r and r["pairs"]]
        if pr:
            rep.add("replicate pairs agreeing with the direction (significant sites)",
                    float(np.mean([r["agree"] / r["pairs"] for r, sg in zip(res, sig, strict=True)
                                   if r and sg and r["pairs"]] or [float("nan")])))
    if len(sample_names) > 1:
        rep.section("Replicate correlation of the methylation rates (Pearson)")
        for (x, y), v in corr["pairs"].items():
            rep.add(f"{x} vs {y}", float(v))
    bio = None
    if model:
        bio = _by_direction(ann, sig, delta, ok)
        rep.section("Significant sites by gene biotype (up / down)")
        for typ, (u, d) in sorted(bio["type"].items(), key=lambda kv: -(kv[1][0] + kv[1][1]))[:15]:
            rep.add(typ, f"{u} / {d}")
        rep.section("Significant sites by region (up / down)")
        for reg, (u, d) in bio["region"].items():
            rep.add(reg, f"{u} / {d}")
    stats_tsv = rep.write_tsv(os.path.join(cfg.out_dir, f"compare_{tag}_stats.tsv"))
    files = {"table": out_tsv, "stats": stats_tsv}

    hist = {"rate_" + cfg.name_a: _hist([r["rate_a"] for r in res if r]),
            "rate_" + cfg.name_b: _hist([r["rate_b"] for r in res if r]),
            "class": [(c, cls_n[c]) for c in classes if cls_n[c]]}
    files["hist"] = P.write_hist(os.path.join(cfg.out_dir, f"compare_{tag}_hist.tsv"), hist)
    if not cfg.no_plots:
        png = plot_compare(cfg, sites, res, sig, p, delta, cov, cls_n, up, down, corr, bio, ann)
        if png:
            files["plot"] = png
    counts = {"sites": len(sites), "tested": int(ok.sum()), "significant": int(sig.sum()), "up": up, "down": down}
    return {"files": files, "counts": counts}


def _hist(v: list[float], bins: int = 20) -> list[tuple[str, int]]:
    h, e = np.histogram(np.clip(v, 0, 1), bins=bins, range=(0, 1))
    return [(f"{e[i]:.2f}", int(h[i])) for i in range(bins)]


def _replicate_corr(sites: list[dict], names: list[str], min_cov: int) -> dict:
    k = len(names)
    rate = np.full((len(sites), k), np.nan)
    for i, s in enumerate(sites):
        for j, (m, n) in enumerate(zip(s["m"], s["n"], strict=True)):
            if n >= min_cov:
                rate[i, j] = m / n
    mat = np.full((k, k), np.nan)
    pairs = {}
    for a in range(k):
        for b in range(k):
            ok = ~np.isnan(rate[:, a]) & ~np.isnan(rate[:, b])
            if ok.sum() > 2 and rate[ok, a].std() > 0 and rate[ok, b].std() > 0:
                mat[a, b] = np.corrcoef(rate[ok, a], rate[ok, b])[0, 1]
                if a < b:
                    pairs[(names[a], names[b])] = mat[a, b]
    return {"matrix": mat, "names": names, "pairs": pairs}


def _by_direction(ann, sig, delta, ok) -> dict:
    out: dict = {"type": {}, "region": {}}
    from ..annotate.classify import REGIONS
    out["region"] = {r: [0, 0] for r in REGIONS}
    for (_name, typ, reg), sg, d, o in zip(ann, sig, delta, ok, strict=True):
        if not (o and sg):
            continue
        k = 0 if d > 0 else 1
        out["type"].setdefault(typ, [0, 0])[k] += 1
        out["region"][reg][k] += 1
    out["type"] = {k: tuple(v) for k, v in out["type"].items()}
    out["region"] = {k: tuple(v) for k, v in out["region"].items()}
    return out


def plot_compare(cfg, sites, res, sig, p, delta, cov, cls_n, up, down, corr, bio, ann=None) -> str | None:
    from ..core import diffplots as D

    plt = P.pyplot()
    if plt is None or not np.isfinite(p).any():
        return None
    a, b = cfg.name_a, cfg.name_b
    rows = [["volcano", "scatter", "cov"], ["hist", "cls", "corr"]]
    heights = [1, 1]
    if bio:
        rows.append(["bio", "bio", "reg"])
        heights.append(1)
    fig, ax = P.figure(plt, rows, f"Differential methylation: {a} vs {b}", (14, 4.2 * len(rows)), heights)
    ok = ~np.isnan(p)
    groups = D.significance_groups(ok, sig, delta, f"FDR {cfg.fdr:g}, |delta| >= {cfg.min_delta:g}", (a, b))
    lab = D.pick_labels([x[0] for x in ann] if ann else None, sig, p)
    crit = f"significant: FDR {cfg.fdr:g}, |delta| >= {cfg.min_delta:g}"
    D.volcano(ax["volcano"], delta, p, groups, a, b, lab, crit)
    D.diff_vs_cov(ax["cov"], delta, cov, groups, a, b, lab, crit)
    ra = np.array([r["rate_a"] if r else np.nan for r in res])
    rb = np.array([r["rate_b"] if r else np.nan for r in res])
    D.scatter(ax["scatter"], rb, ra, groups, f"mean rate {b}", f"mean rate {a}", "Methylation rate",
              legend_title=crit)
    ax["scatter"].plot([0, 1], [0, 1], color=P.INK2, lw=1, ls=":")
    D.label_points(ax["scatter"], rb, ra, lab)
    # rate distributions
    for k, (r_, name) in enumerate(((ra, a), (rb, b))):
        v = r_[~np.isnan(r_)]
        if v.size:
            h, e = np.histogram(v, bins=20, range=(0, 1))
            ax["hist"].stairs(h, e, color=(D.COLOR_A, D.COLOR_B)[k], lw=2, label=f"{name} ({v.size:,})")
    ax["hist"].set_xlabel("methylation rate", fontsize=8, color=P.INK2)
    ax["hist"].set_ylabel("sites", fontsize=8, color=P.INK2)
    ax["hist"].legend(fontsize=7.5, frameon=False, labelcolor=P.INK)
    P.title(ax["hist"], "Distribution of the methylation rates")
    def nice(c: str) -> str:  # the group names instead of A / B
        for k, name in (("_A", a), ("_B", b)):
            if c.endswith(k):
                return c[:-2].replace("_", " ") + " " + name
        return c.replace("_", " ")

    items = [(nice(c), float(n)) for c, n in cls_n.items() if n] + [(f"significant, higher in {a}", float(up)),
                                                              (f"significant, higher in {b}", float(down))]
    P.hbars(ax["cls"], items, "Site classes and significant sites", f"{len(sites):,} sites", pct=False)
    ax["cls"].set_xlabel("sites\ngained in X: called only in X, other group covered\n"
                         "uncovered in X: X lacks coverage, called in the other\n"
                         "low support: called in too few replicates", fontsize=6.5, color=P.INK2)
    for patch, col in zip(ax["cls"].patches[-2:], (D.COLOR_A, D.COLOR_B), strict=False):
        patch.set_color(col)
    _heatmap(ax["corr"], corr)
    if bio:
        types = sorted(bio["type"].items(), key=lambda kv: -(kv[1][0] + kv[1][1]))[:8]
        _updown(ax["bio"], types, "Significant sites by gene biotype", a, b)
        _updown(ax["reg"], [(k, v) for k, v in bio["region"].items() if v[0] + v[1]], "by region", a, b)
    return P.save(fig, os.path.join(cfg.out_dir, f"compare_{a}_vs_{b}.png"))


def _updown(ax, items, heading: str, a: str, b: str) -> None:
    from ..core.diffplots import COLOR_A, COLOR_B

    P.title(ax, heading)
    if not items:
        P.empty(ax, "no significant sites")
        return
    k = max(len(items), 5)
    y = np.arange(len(items))[::-1] + (k - len(items))  # items at the top, room for the legend below
    ax.set_ylim(-0.5, k - 0.5)
    ax.barh(y, [v[0] for _, v in items], height=0.6, color=COLOR_A, label=f"higher in {a}")
    ax.barh(y, [-v[1] for _, v in items], height=0.6, color=COLOR_B, label=f"higher in {b}")
    ax.set_yticks(y, [k for k, _ in items], fontsize=8, color=P.INK)
    ax.axvline(0, color=P.INK2, lw=1)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("sites", fontsize=8, color=P.INK2)
    ax.legend(fontsize=7.5, frameon=False, labelcolor=P.INK, loc="lower right")


def _heatmap(ax, corr: dict) -> None:
    from matplotlib.colors import LinearSegmentedColormap

    m = corr["matrix"]
    P.title(ax, "Replicate correlation", "Pearson, methylation rates")
    if m.size < 4 or np.isnan(m).all():
        P.empty(ax, "no replicates")
        return
    cmap = LinearSegmentedColormap.from_list("seq", [P.SURFACE, P.SERIES[0]])
    ax.grid(False)
    ax.imshow(np.nan_to_num(m), cmap=cmap, vmin=min(0.0, float(np.nanmin(m))), vmax=1)
    k = len(corr["names"])
    ax.set_xticks(range(k), corr["names"], fontsize=8, color=P.INK, rotation=40, ha="right")
    ax.set_yticks(range(k), corr["names"], fontsize=8, color=P.INK)
    for i in range(k):
        for j in range(k):
            if not np.isnan(m[i, j]):
                ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=8,
                        color="white" if m[i, j] > 0.6 else P.INK)
