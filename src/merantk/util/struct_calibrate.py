"""Calibrate the secondary structure flag of ``merantk annotate --structure`` with a knockout.

A ``merantk joint`` table of a knockout of the methyltransferase (e.g. Nsun2) against the wild type
splits the sites into two classes:

* *dependent*: significantly lower in the knockout, methylated in the wild type: real m5C sites;
* *persistent*: methylated in the knockout as well, not significant, and not of an excluded motif class
  (e.g. CUCCA, NSUN6): enriched for artefacts such as Cs that resist conversion.

Both classes are folded (``structure.site_unpaired``) at one or more temperatures. If structure causes
false positives, persistent sites are more often paired: the AUC of the paired-ness score
(1 - unpaired probability) for persistent against dependent sites measures how well the flag
separates them (0.5: not at all), and the flagged share of both classes per threshold gives the
threshold to use."""

from __future__ import annotations

import logging
import random

import numpy as np

from ..annotate.classify import _genome_context, motif_class, read_motifs
from ..annotate.structure import StructParams, site_unpaired
from ..core.io import open_text

log = logging.getLogger("merantk.struct_calibrate")

THRESHOLDS = [round(0.05 * k, 2) for k in range(1, 20)]
MAX_DEP_FLAGGED = 0.05  # threshold that flags at most this share of the dependent (real) sites


def read_classes(path: str, ko: str, min_rate: float, fasta: str, exclude: set[str], motifs_file: str | None = None
                 ) -> tuple[list[tuple[str, int, str]], list[tuple[str, int, str]], str]:
    """(dependent, persistent) sites of a ``merantk joint`` diff table, and the wild type group."""
    import pysam

    motifs = read_motifs(motifs_file or None)
    fa = pysam.FastaFile(fasta)
    dep: list[tuple[str, int, str]] = []
    per: list[tuple[str, int, str]] = []
    wt = ""
    ix: dict[str, int] = {}
    with open_text(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = [h.lstrip("#") for h in f]
                groups = [h[len("methRate."):] for h in names if h.startswith("methRate.")]
                if ko not in groups or len(groups) != 2:
                    raise ValueError(f"--ko {ko}: the table has the groups {', '.join(groups)}")
                wt = groups[1 - groups.index(ko)]
                ix = {k: names.index(k) for k in ("SeqID", "refPos", "refStrand", "significant")}
                ix["ko"], ix["wt"] = names.index(f"methRate.{ko}"), names.index(f"methRate.{wt}")
                continue
            if not ix or not line.strip():
                continue
            try:
                r_ko, r_wt = float(f[ix["ko"]]), float(f[ix["wt"]])
            except ValueError:
                continue
            site = (f[ix["SeqID"]], int(f[ix["refPos"]]), f[ix["refStrand"]])
            sig = f[ix["significant"]] == "1"
            if sig and r_ko < r_wt and r_wt >= min_rate:
                dep.append(site)
            elif not sig and r_ko >= min_rate:
                ctx = _genome_context(fa, site[0], site[1], site[2], 5)
                if ctx is not None and motif_class(ctx[:5].lower() + ctx[5] + ctx[6:].lower(), motifs) in exclude:
                    continue
                per.append(site)
    if not ix:
        raise ValueError(f"No header line in {path}")
    return dep, per, wt


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """P(score of a positive > score of a negative), ties count 1/2 (Mann-Whitney)."""
    from scipy.stats import rankdata

    r = rankdata(np.concatenate([pos, neg]))
    n1, n0 = len(pos), len(neg)
    return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def calibrate(diff: str, ko: str, fasta: str, temps: list[float], w: int = 100, span: int = 100,
              min_rate: float = 0.1, max_sites: int = 5000, exclude: tuple[str, ...] = ("CUCCA-overlap",),
              motifs: str | None = None, workers: int = 1, seed: int = 1) -> dict:
    dep, per, wt = read_classes(diff, ko, min_rate, fasta, set(exclude), motifs)
    rng = random.Random(seed)
    if len(dep) > max_sites:
        dep = rng.sample(dep, max_sites)
    if len(per) > max_sites:
        per = rng.sample(per, max_sites)
    log.info("%s vs %s: %d dependent, %d persistent sites", ko, wt, len(dep), len(per))
    if not dep or not per:
        raise ValueError(f"Too few sites to calibrate: {len(dep)} dependent, {len(per)} persistent")
    res: dict = {"ko": ko, "wt": wt, "n_dependent": len(dep), "n_persistent": len(per), "temps": {}}
    for t in temps:
        vals = site_unpaired(dep + per, fasta, StructParams(w=w, span=span, temp=t), workers)
        u_dep = np.array([v for v in vals[:len(dep)] if v is not None])
        u_per = np.array([v for v in vals[len(dep):] if v is not None])
        rates = [(th, float((u_dep < th).mean()), float((u_per < th).mean())) for th in THRESHOLDS]
        best = max(rates, key=lambda r: r[2] - r[1])
        safe = [r for r in rates if r[1] <= MAX_DEP_FLAGGED]
        res["temps"][t] = {
            "auc": auc(1 - u_per, 1 - u_dep), "u_dependent": u_dep, "u_persistent": u_per, "rates": rates,
            "youden": best, "safe": safe[-1] if safe else None,
            "median_dependent": float(np.median(u_dep)), "median_persistent": float(np.median(u_per))}
        r = res["temps"][t]
        log.info("%g degC: AUC %.3f (persistent more paired than dependent: > 0.5); best threshold %.2f flags "
                 "%.1f%% persistent, %.1f%% dependent sites", t, r["auc"], best[0], 100 * best[2], 100 * best[1])
    return res


def write(prefix: str, res: dict, no_plots: bool = False) -> dict[str, str]:
    from ..core.report import Report

    rep = Report(f"merantk struct-calibrate: {res['ko']} (knockout) vs {res['wt']}")
    rep.section("Sites")
    rep.add("dependent (lower in the knockout)", res["n_dependent"])
    rep.add("persistent (methylated in the knockout, not excluded motifs)", res["n_persistent"])
    for t, r in res["temps"].items():
        rep.section(f"{t:g} degC")
        rep.add("AUC (persistent more paired than dependent)", r["auc"])
        rep.add("median unpaired probability, dependent", r["median_dependent"])
        rep.add("median unpaired probability, persistent", r["median_persistent"])
        th, fd, fp = r["youden"]
        rep.add("threshold of maximal Youden J (--struct-max-unpaired)", th)
        rep.add("  flagged dependent sites at it (%)", 100 * fd)
        rep.add("  flagged persistent sites at it (%)", 100 * fp)
        if r["safe"]:
            th, fd, fp = r["safe"]
            rep.add(f"largest threshold flagging <= {100 * MAX_DEP_FLAGGED:g}% dependent sites", th)
            rep.add("  flagged persistent sites at it (%)", 100 * fp)
    print(rep.text())
    files = {"stats": rep.write_tsv(prefix + "_struct_calib.tsv")}
    with open(prefix + "_struct_calib_thresholds.tsv", "w") as fh:
        fh.write("temperature\tthreshold\tflagged_dependent\tflagged_persistent\n")
        for t, r in res["temps"].items():
            for th, fd, fp in r["rates"]:
                fh.write(f"{t:g}\t{th:.2f}\t{fd:.4f}\t{fp:.4f}\n")
    files["thresholds"] = prefix + "_struct_calib_thresholds.tsv"
    if not no_plots:
        png = _plot(prefix + "_struct_calib.png", res)
        if png:
            files["plot"] = png
    return files


def _plot(path: str, res: dict) -> str | None:
    from ..core import plots as P

    plt = P.pyplot()
    if plt is None:
        return None
    fig, ax = P.figure(plt, [["roc", "rate"]], f"Structure flag: {res['ko']} (knockout) vs {res['wt']}", (12, 4.8),
                       [1])
    a = ax["roc"]
    a.plot([0, 1], [0, 1], color=P.INK2, lw=1, ls=":")
    for k, (t, r) in enumerate(res["temps"].items()):
        s_per, s_dep = 1 - r["u_persistent"], 1 - r["u_dependent"]
        cut = np.unique(np.concatenate([s_per, s_dep, [np.inf]]))[::-1]
        tpr = [(s_per >= c).mean() for c in cut]
        fpr = [(s_dep >= c).mean() for c in cut]
        a.plot(fpr, tpr, color=P.SERIES[k % len(P.SERIES)], lw=2, label=f"{t:g} °C, AUC {r['auc']:.2f}")
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.set_xlabel("dependent (real) sites flagged", fontsize=8, color=P.INK2)
    a.set_ylabel("persistent sites flagged", fontsize=8, color=P.INK2)
    a.legend(fontsize=7.5, frameon=False, labelcolor=P.INK, loc="lower right")
    P.title(a, "Paired-ness of persistent vs dependent sites",
            f"{res['n_persistent']:,} persistent, {res['n_dependent']:,} dependent sites")
    a = ax["rate"]
    for k, (t, r) in enumerate(res["temps"].items()):
        col = P.SERIES[k % len(P.SERIES)]
        th = [x[0] for x in r["rates"]]
        a.plot(th, [100 * x[2] for x in r["rates"]], color=col, lw=2, label=f"{t:g} °C persistent")
        a.plot(th, [100 * x[1] for x in r["rates"]], color=col, lw=2, ls="--", label=f"{t:g} °C dependent")
    a.set_xlabel("threshold (--struct-max-unpaired)", fontsize=8, color=P.INK2)
    a.set_ylabel("% of the sites flagged", fontsize=8, color=P.INK2)
    a.set_ylim(bottom=0)
    a.legend(fontsize=7, frameon=False, labelcolor=P.INK, ncol=2)
    P.title(a, "Flagged sites per threshold", "solid: persistent, dashed: dependent (real) sites")
    return P.save(fig, path)
