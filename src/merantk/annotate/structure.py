"""Local secondary structure around m5C sites (ViennaRNA).

Bisulfite deaminates only single-stranded C, so a C in a stem that survives the reaction (about
60 degC, high salt) can stay unconverted and look methylated. Every site is folded in the centre of
its own window of +-``w`` bases (partition function, base pairs spanning at most ``span`` <= ``w``
nt, so every possible partner of the site is in the window), and the probability that the site is
unpaired is reported. Unlike RNAplfold, which averages over all windows containing the site, this
does not count a site as unpaired in the windows that cut its stem (long-range stems, e.g. tRNA)."""

from __future__ import annotations

import logging
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np

from ..core.procpool import ordered_map

log = logging.getLogger("merantk.structure")

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
BATCH = 100  # sites per worker job


@dataclass
class StructParams:
    w: int = 100  # bases of context on both sides of the site
    span: int = 100  # maximal base pair span (capped to w)
    temp: float = 60.0  # degC: bisulfite conversion is done at about 60 degC
    salt: float | None = None  # mol/l, None: ViennaRNA default (1.021)
    max_unpaired: float = 0.2  # struct_flag: unpaired probability below this


def import_rna():
    try:
        import RNA
    except ImportError:
        raise ValueError("--structure needs ViennaRNA (conda install -c bioconda viennarna)") from None
    return RNA


def unpaired(seq: str, p: StructParams) -> np.ndarray:
    """Probability that each base of ``seq`` (RNA or DNA alphabet) is unpaired."""
    RNA = import_rna()
    md = RNA.md()
    md.temperature = p.temp
    if p.salt is not None:
        md.salt = p.salt
    md.max_bp_span = min(p.span, p.w)
    fc = RNA.fold_compound(seq.upper().replace("T", "U"), md)
    fc.pf()
    bpp = np.array(fc.bpp())
    return 1.0 - (bpp.sum(0) + bpp.sum(1))[1:]


_W: dict = {}


def _init(fasta: str, p: StructParams) -> None:
    import pysam

    _W["fa"] = pysam.FastaFile(fasta)
    _W["p"] = p


def _fold_one(contig: str, pos: int, strand: str) -> float | None:
    fa, p = _W["fa"], _W["p"]
    if contig not in fa.references:
        return None
    n = fa.get_reference_length(contig)
    if not 1 <= pos <= n:
        return None
    a, b = max(0, pos - 1 - p.w), min(n, pos + p.w)
    seq = fa.fetch(contig, a, b)
    i = pos - 1 - a
    if strand == "-":
        seq = seq.translate(_COMP)[::-1]
        i = len(seq) - 1 - i
    return float(min(max(unpaired(seq, p)[i], 0.0), 1.0))


def _fold(batch: list[tuple[str, int, str]]) -> list[float | None]:
    return [_fold_one(*s) for s in batch]


def site_unpaired(sites: list[tuple[str, int, str]], fasta: str, p: StructParams,
                  workers: int = 1) -> list[float | None]:
    """Unpaired probability of every (contig, 1-based pos, strand) site, in input order."""
    import_rna()
    import pysam

    pysam.FastaFile(fasta).close()  # writes a missing .fai once; workers racing to write it read a partial one
    batches = [sites[k:k + BATCH] for k in range(0, len(sites), BATCH)]
    if workers > 1 and len(batches) > 1:
        results: Iterable = ordered_map(_fold, batches, workers, initializer=_init, initargs=(fasta, p))
    else:
        _init(fasta, p)
        results = map(_fold, batches)
    out = [v for r in results for v in r]
    if (miss := sum(v is None for v in out)):
        log.warning("%d of %d sites were not folded (contig not in %s, or position outside of it)", miss, len(out),
                    fasta)
    return out


def control_sites(fa, site: tuple[str, int, str], k: int, window: int, called: set) -> list[tuple[str, int, str]]:
    """``k`` control Cs for a site: same contig and strand, within +-``window`` nt, same two bases 3' of
    the C (on the RNA) if possible, else the same next base, else any C; never a called site. The choice
    is reproducible (random generator seeded with the site)."""
    import random

    contig, pos, strand = site
    if contig not in fa.references:
        return []
    n = fa.get_reference_length(contig)
    a, b = max(0, pos - 1 - window), min(n, pos + window)
    seq = fa.fetch(contig, a, b).upper()
    if strand == "-":
        seq = seq.translate(_COMP)[::-1]

    def gpos(j: int) -> int:
        return a + j + 1 if strand == "+" else a + len(seq) - j

    si = pos - 1 - a if strand == "+" else len(seq) - (pos - a)
    ctx = seq[si + 1:si + 3]
    tiers: list[list[int]] = [[], [], []]
    for j, ch in enumerate(seq):
        if ch != "C" or j == si or (contig, gpos(j), strand) in called:
            continue
        nxt = seq[j + 1:j + 3]
        tiers[0 if len(ctx) == 2 and nxt == ctx else 1 if nxt[:1] == ctx[:1] else 2].append(j)
    rng = random.Random(f"{contig}:{pos}:{strand}")
    out: list[int] = []
    for t in tiers:
        need = k - len(out)
        if need <= 0:
            break
        out += rng.sample(t, min(need, len(t)))
    return [(contig, gpos(j), strand) for j in out]


def site_unpaired_bg(sites: list[tuple[str, int, str]], fasta: str, p: StructParams, workers: int = 1,
                     k: int = 0, window: int = 1000) -> tuple[list[float | None], list[list[float]]]:
    """Unpaired probability of every site and of its ``k`` control Cs (``control_sites``)."""
    if k <= 0:
        return site_unpaired(sites, fasta, p, workers), [[] for _ in sites]
    import pysam

    fa = pysam.FastaFile(fasta)
    called = set(sites)
    ctrl = [control_sites(fa, s, k, window, called) for s in sites]
    fa.close()
    flat = [c for cs in ctrl for c in cs]
    vals = site_unpaired(sites + flat, fasta, p, workers)
    bg: list[list[float]] = []
    i = len(sites)
    for cs in ctrl:
        bg.append([v for v in vals[i:i + len(cs)] if v is not None])
        i += len(cs)
    return vals[:len(sites)], bg


def struct_columns(v: float | None, p: StructParams) -> list[str]:
    """``struct_unpaired``, ``struct_flag`` of a site."""
    if v is None:
        return [".", "."]
    return [f"{v:.3f}", "1" if v < p.max_unpaired else "0"]


STRUCT_COLS = ["struct_unpaired", "struct_flag"]


def table_sites(path: str, chr_prefix: str = "") -> Iterator[tuple[str, int, str]]:
    """(contig, pos, strand) of the data lines of a meRanCall / meRanCompare table."""
    from ..core.io import open_text

    ix = {"SeqID": 0, "refPos": 1, "refStrand": 2}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                names = line.rstrip("\n").lstrip("#").split("\t")
                ix.update({k: names.index(k) for k in ix if k in names})
                continue
            if not line.strip() or line.startswith("No significant"):
                continue
            f = line.rstrip("\n").split("\t")
            yield chr_prefix + f[ix["SeqID"]], int(f[ix["refPos"]]), f[ix["refStrand"]]


def annotate_structure(cfg) -> dict:
    """Structure columns only (``--structure`` without ``--classify``): no annotation file needed."""
    import sys

    from ..core.io import open_text

    p = params_from(cfg)
    vals, bg = site_unpaired_bg(list(table_sites(cfg.tab, cfg.chr_prefix)), cfg.genome, p, max(cfg.parallel, 1),
                                cfg.struct_background, cfg.struct_bg_window)
    out = open(cfg.out, "w") if cfg.out else None
    fh_out = out or sys.stdout
    summ = StructSummary(p)
    for v, b in zip(vals, bg, strict=True):
        summ.add(v, bg=b)
    k = 0
    try:
        with open_text(cfg.tab) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("#"):
                    fh_out.write(line + "\t" + "\t".join(STRUCT_COLS) + "\n")
                    continue
                if not line.strip() or line.startswith("No significant"):
                    continue
                fh_out.write(line + "\t" + "\t".join(struct_columns(vals[k], p)) + "\n")
                k += 1
    finally:
        if out:
            out.close()
    res = {"sites": k, "structure": summ}
    if cfg.summary:
        res["files"] = write_summary(cfg.summary, summ, k, bool(cfg.no_plots))
    return res


def write_summary(prefix: str, summ: StructSummary, n: int, no_plots: bool = False) -> dict[str, str]:
    """``<prefix>_annot_stats.tsv``, ``_annot_hist.tsv``, ``_annot_stats.png`` of ``--structure`` alone."""
    from ..core import plots as P
    from ..core.report import Report

    rep = Report("merantk annotate summary")
    rep.section("Sites")
    rep.add("sites", n)
    summ.report(rep, n)
    files = {"stats": rep.write_tsv(prefix + "_annot_stats.tsv"),
             "hist": P.write_hist(prefix + "_annot_hist.tsv", summ.hists())}
    plt = P.pyplot() if not no_plots else None
    if plt is not None:
        fig, ax = P.figure(plt, [["hist"]], "Secondary structure of the sites", (7, 4), [1])
        summ.plot_hist(ax["hist"])
        files["plot"] = P.save(fig, prefix + "_annot_stats.png")
    return files


HIST_BINS = 20
GROUP_TOP = 10


class StructSummary:
    """Unpaired probabilities of the folded sites: histogram, flagged sites overall and by group (biotype)."""

    def __init__(self, p: StructParams):
        self.p = p
        self.hist = np.zeros(HIST_BINS, np.int64)
        self.flagged = self.folded = 0
        self.groups: dict[str, list[int]] = {}  # group: [flagged, folded, control flagged, control folded]
        self.bg_hist = np.zeros(HIST_BINS, np.int64)
        self.bg_flagged = self.bg_folded = 0

    def add(self, v: float | None, group: str | None = None, bg: list[float] | None = None) -> None:
        """A site (unpaired probability ``v``, None: not folded) and its control Cs (``bg``)."""
        if v is None:
            return
        f = int(v < self.p.max_unpaired)
        self.hist[min(int(v * HIST_BINS), HIST_BINS - 1)] += 1
        self.flagged += f
        self.folded += 1
        bf = 0
        for u in bg or []:
            self.bg_hist[min(int(u * HIST_BINS), HIST_BINS - 1)] += 1
            bf += u < self.p.max_unpaired
        self.bg_flagged += bf
        self.bg_folded += len(bg or [])
        if group is not None:
            g = self.groups.setdefault(group, [0, 0, 0, 0])
            g[0] += f
            g[1] += 1
            g[2] += bf
            g[3] += len(bg or [])

    @staticmethod
    def enrichment(f: int, n: int, bf: int, bn: int) -> tuple[float, float, float] | None:
        """Flagged share of the sites / of the controls, with a 95 % confidence interval (log ratio, Katz)."""
        if not n or not bn or not f or not bf:
            return None
        p1, p0 = f / n, bf / bn
        r = p1 / p0
        se = float(np.sqrt((1 - p1) / f + (1 - p0) / bf))
        return r, r * float(np.exp(-1.96 * se)), r * float(np.exp(1.96 * se))

    def top_groups(self) -> list[tuple[str, int, int, int, int]]:
        """(group, flagged, folded, control flagged, control folded) of the groups with most folded sites,
        the rest as ``other``."""
        g = sorted(self.groups.items(), key=lambda kv: -kv[1][1])
        top = [(k, *v) for k, v in g[:GROUP_TOP]]
        if len(g) > GROUP_TOP:
            top.append(("other", *(sum(v[i] for _, v in g[GROUP_TOP:]) for i in range(4))))
        return top

    def report(self, rep, n: int) -> None:
        rep.section("Secondary structure")
        rep.add("sites folded", self.folded, n or None, 1)
        rep.add("in a stable structure (struct_flag)", self.flagged, self.folded or None, 1)
        if self.bg_folded:
            rep.add("control Cs folded", self.bg_folded)
            rep.add("control Cs in a stable structure (expected)", self.bg_flagged, self.bg_folded, 1)
            e = self.enrichment(self.flagged, self.folded, self.bg_flagged, self.bg_folded)
            if e:
                rep.add("enrichment of flagged sites over the controls", e[0])
                rep.add("enrichment, 95% CI lower", e[1], None, 1)
                rep.add("enrichment, 95% CI upper", e[2], None, 1)
        if self.groups:
            rep.section("Sites in a stable structure by gene biotype (flagged / folded)")
            for k, f, m, bf, bm in self.top_groups():
                rep.add(f"{k} flagged", f, m or None, 1)
                if bm:
                    rep.add(f"{k} control Cs flagged (expected)", bf, bm, 2)

    def hists(self) -> dict[str, list[tuple[str, float]]]:
        h: dict[str, list[tuple[str, float]]] = {
            "struct_unpaired": [(f"{i / HIST_BINS:.2f}", int(c)) for i, c in enumerate(self.hist)]}
        if self.groups:
            h["struct_flag_biotype"] = [(k, round(100.0 * f / m, 3)) for k, f, m, _, _ in self.top_groups() if m]
        if self.bg_folded:
            h["struct_unpaired_bg"] = [(f"{i / HIST_BINS:.2f}", int(c)) for i, c in enumerate(self.bg_hist)]
            if self.groups:
                h["struct_flag_bg_biotype"] = [(k, round(100.0 * bf / bm, 3)) for k, _, m, bf, bm in self.top_groups()
                                               if m and bm]
        return h

    def plot_hist(self, ax) -> None:
        from ..core import plots as P

        if not self.folded:
            P.empty(ax, "no sites folded")
            return
        x = np.arange(HIST_BINS) / HIST_BINS
        cols = [P.SERIES[1] if xi + 1 / HIST_BINS <= self.p.max_unpaired + 1e-9 else P.SERIES[0] for xi in x]
        ax.bar(x, self.hist, width=1 / HIST_BINS, align="edge", color=cols, edgecolor=P.SURFACE, linewidth=1)
        ax.axvline(self.p.max_unpaired, color=P.INK2, lw=1, ls=":")
        sub = (f"{self.flagged:,} of {self.folded:,} sites ({100.0 * self.flagged / self.folded:.1f}%) in a stable "
               f"structure (unpaired < {self.p.max_unpaired:g}; {self.p.temp:g} \u00b0C, \u00b1{self.p.w} nt)")
        if self.bg_folded:
            exp = self.bg_hist * self.folded / self.bg_folded
            e = self.enrichment(self.flagged, self.folded, self.bg_flagged, self.bg_folded)
            label = (f"control Cs (scaled): {100.0 * self.bg_flagged / self.bg_folded:.1f}% flagged"
                     + (f"\nenrichment {e[0]:.2f} (95% CI {e[1]:.2f}-{e[2]:.2f})" if e else ""))
            ax.step(np.append(x, 1.0), np.append(exp, exp[-1]), where="post", color=P.INK2, lw=1.5, label=label)
            ax.legend(fontsize=7.5, frameon=False, labelcolor=P.INK, loc="upper center")
        ax.set_xlim(0, 1)
        ax.grid(axis="x", visible=False)
        ax.set_xlabel("probability that the site is unpaired", fontsize=8, color=P.INK2)
        ax.set_ylabel("sites", fontsize=8, color=P.INK2)
        P.title(ax, "Secondary structure at the sites", sub)

    def plot_groups(self, ax) -> None:
        from ..core import plots as P

        top = [g for g in self.top_groups() if g[2]]
        items = [(f"{k} ({m:,})", 100.0 * f / m) for k, f, m, _, _ in top]
        P.hbars(ax, items, "Sites in a stable structure by gene biotype",
                "% of the folded sites of the biotype" + ("; \u25c6 control Cs" if self.bg_folded else ""),
                color=P.SERIES[1])
        if self.bg_folded and items:
            y = np.arange(len(items))[::-1]
            xs = [100.0 * bf / bm if bm else np.nan for _, _, _, bf, bm in top]
            ax.scatter(xs, y, marker="D", s=22, color=P.INK, zorder=3)


def params_from(cfg) -> StructParams:
    if not cfg.genome:
        raise ValueError("--structure needs the reference sequence: --genome FASTA")
    if cfg.structure < 5:
        raise ValueError("--structure W: fold at least +-5 bases around the site")
    if cfg.struct_background < 0:
        raise ValueError("--struct-background K: K >= 0 control Cs per site")
    return StructParams(w=cfg.structure, span=cfg.struct_span, temp=cfg.struct_temp,
                        salt=cfg.struct_salt or None, max_unpaired=cfg.struct_max_unpaired)
