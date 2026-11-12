"""Site classification (``merantk annotate --classify``): gene, biotype, region (5'UTR, CDS, 3'UTR,
non-coding exon, intron, intergenic) and position along the mRNA (metagene), the sequence motif class
of the site, and optionally overlap with known SNPs and known sites; summary table and plots.

The region of a site is taken from the transcript of the overlapping genes in which it falls in the
most specific region (CDS > 5'UTR > 3'UTR > ncRNA exon > intron); the metagene position runs from 0 to 3
across 5'UTR, CDS and 3'UTR of that transcript (in spliced coordinates)."""

from __future__ import annotations

import bisect
import logging
import os
import re
from dataclasses import dataclass, field

import numpy as np

from ..core import logo as L
from ..core import plots as P
from ..core.io import open_text
from ..core.report import Report
from .annotate import FeatureIndex, _attrs
from .structure import STRUCT_COLS, StructSummary, params_from, site_unpaired_bg, struct_columns, table_sites

log = logging.getLogger("merantk.annotate")

REGIONS = ["CDS", "5'UTR", "3'UTR", "ncRNA_exon", "intron", "intergenic"]
_RANK = {r: i for i, r in enumerate(REGIONS)}
MOTIF_FILE = os.path.join(os.path.dirname(__file__), "motifs.tsv")
META_BINS = 15  # bins per region (5'UTR, CDS, 3'UTR) of the metagene histogram
DENS_POINTS = 300  # points of the metagene density curve


def metagene_density(vals: list[float]) -> tuple[np.ndarray, np.ndarray] | None:
    """Density of the sites along the mRNA (0 = 5'UTR start, 1 = start codon, 2 = stop codon, 3 = 3' end):
    Gaussian kernel density (Silverman bandwidth) with reflection at 0 and 3, so that it does not drop at
    the ends; integrates to 1 over [0, 3]. None for fewer than 5 sites."""
    from scipy.ndimage import gaussian_filter1d

    v = np.asarray(vals, dtype=np.float64)
    if v.size < 5:
        return None
    h = 1.06 * max(float(v.std()), 0.02) * v.size ** -0.2  # bandwidth (in metagene units)
    dx = 3.0 / DENS_POINTS
    hist, _ = np.histogram(v, bins=DENS_POINTS, range=(0.0, 3.0))
    dens = gaussian_filter1d(hist.astype(np.float64), h / dx, mode="reflect")
    dens /= dens.sum() * dx
    return (np.arange(DENS_POINTS) + 0.5) * dx, dens


def read_context(f_ctx: str, flank: int) -> str | None:
    """+-``flank`` bases around the upper-case site base of a seqContext (RNA strand), None if the
    context is shorter."""
    c0 = next((i for i, ch in enumerate(f_ctx) if ch.isupper()), None)
    if c0 is None or c0 - flank < 0 or c0 + flank >= len(f_ctx):
        return None
    return f_ctx[c0 - flank:c0 + flank + 1].upper()


@dataclass
class Transcript:
    tid: str
    strand: str
    starts: list[int] = field(default_factory=list)  # exons, 1-based closed, sorted
    ends: list[int] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)
    cum: list[int] = field(default_factory=list)  # spliced length of the exons before each exon
    length: int = 0
    t_cds: tuple[int, int] | None = None  # CDS start / end in transcript coordinates

    def finish(self) -> None:
        order = sorted(range(len(self.starts)), key=lambda i: self.starts[i])
        self.starts = [self.starts[i] for i in order]
        self.ends = [self.ends[i] for i in order]
        tot = 0
        self.cum = []
        for s, e in zip(self.starts, self.ends, strict=True):
            self.cum.append(tot)
            tot += e - s + 1
        self.length = tot
        if self.cds:
            a = self.tpos(min(c[0] for c in self.cds))
            b = self.tpos(max(c[1] for c in self.cds))
            if a is not None and b is not None:
                self.t_cds = (min(a, b), max(a, b))

    def tpos(self, pos: int) -> int | None:
        """Position along the transcript (0-based, 5' to 3') of a genomic position, None if not exonic."""
        i = bisect.bisect_right(self.starts, pos) - 1
        if i < 0 or pos > self.ends[i]:
            return None
        t = self.cum[i] + pos - self.starts[i]
        return t if self.strand != "-" else self.length - 1 - t

    def classify(self, pos: int) -> tuple[str, float | None]:
        t = self.tpos(pos)
        if t is None:
            return "intron", None
        return self.classify_t(t)

    def classify_t(self, t: int) -> tuple[str, float | None]:
        """Region of a position along the transcript (0-based, 5' to 3')."""
        if self.t_cds is None:
            return "ncRNA_exon", None
        a, b = self.t_cds
        if t < a:
            return "5'UTR", t / max(a, 1)
        if t > b:
            return "3'UTR", 2.0 + (t - b - 1) / max(self.length - b - 1, 1)
        return "CDS", 1.0 + (t - a) / max(b - a + 1, 1)


@dataclass
class GeneModel:
    index: dict[str, FeatureIndex]  # contig -> genes
    genes: dict[str, dict]  # gene_id -> name, type, transcripts
    tx: dict[str, tuple[str, Transcript]] = field(default_factory=dict)  # transcript_id -> gene_id, transcript

    def classify(self, contig: str, pos: int, strand: str) -> tuple[str, str, str, str, float | None]:
        """gene id, name, type, region and metagene coordinate of a site. ``contig`` is a chromosome of the
        annotation, or a transcript id (sites in transcript coordinates, meRanT): the transcript and its gene."""
        fi = self.index.get(contig)
        if fi is None and contig in self.tx:
            gid, tr = self.tx[contig]
            g = self.genes[gid]
            if strand == "-":  # antisense to the transcript
                return gid, g["name"], g["type"], "antisense", None
            if not 1 <= pos <= tr.length:
                return gid, g["name"], g["type"], "-", None
            reg, meta = tr.classify_t(pos - 1)
            return gid, g["name"], g["type"], reg, meta
        best = None
        if fi is not None:
            for i in fi.overlaps(pos, pos, strand):
                gid = fi.names[i]
                g = self.genes[gid]
                reg, meta = "intron", None
                for tr in g["transcripts"]:
                    r, m = tr.classify(pos)
                    if _RANK[r] < _RANK[reg] or (reg == "intron" and r == "intron" and meta is None):
                        reg, meta = r, m
                key = (_RANK[reg], gid)
                if best is None or key < best[0]:
                    best = (key, gid, g["name"], g["type"], reg, meta)
        if best is None:
            return "-", "-", "-", "intergenic", None
        return best[1], best[2], best[3], best[4], best[5]


def read_gene_model(path: str, prefix: str = "", name_attr: str = "gene_name") -> GeneModel:
    """``name_attr``: the GTF attribute used as each gene's ``name`` (falls back to its ``gene_id``
    if absent). The default, ``gene_name``, is the display symbol; ``merantk t id2gene`` passes
    ``gene_id`` instead, so the transcript -> gene map it writes is keyed by the stable id."""
    genes: dict[str, dict] = {}
    spans: dict[str, list] = {}
    txs: dict[str, Transcript] = {}
    tx_gene: dict[str, str] = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon", "CDS", "transcript"):
                continue
            a = _attrs(f[8], True)
            gid = a.get("gene_id")
            if not gid:
                continue
            if f[2] == "gene":
                genes.setdefault(gid, {"name": a.get(name_attr, gid), "type": a.get("gene_type") or
                                       a.get("gene_biotype") or "-", "transcripts": []})
                spans.setdefault(prefix + f[0], []).append((int(f[3]), int(f[4]), f[6], gid))
                continue
            tid = a.get("transcript_id")
            if not tid:
                continue
            tr = txs.setdefault(tid, Transcript(tid, f[6]))
            tx_gene[tid] = gid
            if f[2] == "exon":
                tr.starts.append(int(f[3]))
                tr.ends.append(int(f[4]))
            elif f[2] == "CDS":
                tr.cds.append((int(f[3]), int(f[4])))
            if gid not in genes:  # GTF without gene lines: the span comes from the exons
                genes[gid] = {"name": a.get(name_attr, gid), "type": a.get("gene_type") or
                              a.get("gene_biotype") or "-", "transcripts": [], "_span": [f[0], f[6], 10**12, 0]}
            elif "_span" in genes[gid]:
                sp = genes[gid]["_span"]
                sp[2], sp[3] = min(sp[2], int(f[3])), max(sp[3], int(f[4]))
    for tid, tr in txs.items():
        tr.finish()
        genes[tx_gene[tid]]["transcripts"].append(tr)
    for gid, g in genes.items():
        sp = g.pop("_span", None)
        if sp:
            spans.setdefault(prefix + sp[0], []).append((sp[2], sp[3], sp[1], gid))
    index: dict[str, FeatureIndex] = {}
    for c, lst in spans.items():
        fi = FeatureIndex()
        fi.build(lst)
        index[c] = fi
    return GeneModel(index, genes, {tid: (tx_gene[tid], tr) for tid, tr in txs.items()})


def read_motifs(path: str | None = None) -> list[tuple[str, re.Pattern]]:
    out = []
    with open(path or MOTIF_FILE) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            name, sep, rx = line.rstrip("\n").partition("\t")
            if not sep:
                raise ValueError(f"{path or MOTIF_FILE}: expected name<TAB>regex, got {line!r}")
            out.append((name, re.compile(rx.strip())))
    return out


def motif_class(context: str, motifs: list[tuple[str, re.Pattern]]) -> str:
    """Class of the site in ``context`` (flanks lower case, the site upper case)."""
    k = next((i for i, ch in enumerate(context) if ch.isupper()), None)
    if k is None:
        return "other"
    marked = context.upper()[:k] + "@" + context.upper()[k + 1:]
    for name, rx in motifs:
        if rx.search(marked):
            return name
    return "other"


class KnownSites:
    """Intervals of a BED file; strand aware if the file has a strand column."""

    def __init__(self, path: str, prefix: str = ""):
        per: dict[str, list] = {}
        self.stranded = False
        with open_text(path) as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                st = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
                self.stranded |= st != "."
                per.setdefault(prefix + f[0], []).append((int(f[1]) + 1, int(f[2]), st, f[3] if len(f) > 3 else "."))
        self.index = {}
        for c, lst in per.items():
            fi = FeatureIndex()
            fi.build(lst)
            self.index[c] = fi

    def overlaps(self, contig: str, pos: int, strand: str) -> bool:
        fi = self.index.get(contig)
        return bool(fi and fi.overlaps(pos, pos, strand if self.stranded else "."))


class Snps:
    """Single nucleotide variants of an indexed VCF/BCF file."""

    def __init__(self, path: str):
        import pysam

        self.vcf = pysam.VariantFile(path)
        self.contigs = set(self.vcf.header.contigs)

    def at(self, contig: str, pos: int) -> bool:
        if contig not in self.contigs:
            return False
        for rec in self.vcf.fetch(contig, pos - 1, pos):
            if rec.pos == pos and len(rec.ref) == 1 and rec.alts and any(len(a) == 1 for a in rec.alts):
                return True
        return False


_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _genome_context(fa, contig: str, pos: int, strand: str, flank: int) -> str | None:
    """+-``flank`` bases of the genome around ``pos`` (1-based) on the strand of the RNA."""
    if contig not in fa.references:
        return None
    a, b = pos - 1 - flank, pos + flank
    if a < 0 or b > fa.get_reference_length(contig):
        return None
    seq = fa.fetch(contig, a, b).upper()
    return seq.translate(_COMP)[::-1] if strand == "-" else seq


def classify_table(cfg) -> dict:
    """Annotate a meRanCall / meRanCompare table (``cfg.tab``) with the site classification."""
    model = read_gene_model(cfg.gff, cfg.chr_prefix_gff)
    motifs = read_motifs(cfg.motifs or None)
    known = KnownSites(cfg.known_sites, cfg.chr_prefix_gff) if cfg.known_sites else None
    snps = Snps(cfg.snp_vcf) if cfg.snp_vcf else None
    struct = params_from(cfg) if cfg.structure else None
    svals, sbg = (site_unpaired_bg(list(table_sites(cfg.tab, cfg.chr_prefix)), cfg.genome, struct,
                                   max(cfg.parallel, 1), cfg.struct_background, cfg.struct_bg_window)
                  if struct else ([], []))
    summ = StructSummary(struct) if struct else None
    out = open(cfg.out, "w") if cfg.out else None
    import sys

    fh_out = out or sys.stdout
    cols = ["gene_id", "gene_name", "gene_type", "region", "metagene", "motif"]
    if known:
        cols.append("known_site")
    if snps:
        cols.append("snp")
    if struct:
        cols += STRUCT_COLS
    regions: dict[str, int] = dict.fromkeys(REGIONS, 0)
    motif_n: dict[str, int] = {}
    meta_h = np.zeros(3 * META_BINS, np.int64)
    flank = max(int(getattr(cfg, "logo_flank", 5)), 0)
    logo = np.zeros((2 * flank + 1, 4), np.int64)
    logo_u = np.zeros_like(logo)  # sites not flagged by --structure (struct_flag 0, or not folded)
    motif_u: dict[str, int] = {}
    fa = None
    if cfg.genome:
        import pysam

        fa = pysam.FastaFile(cfg.genome)
    meta_vals: list[float] = []
    types: dict[str, int] = {}
    type_genes: dict[str, set] = {}
    type_region: dict[tuple[str, str], int] = {}
    n = n_known = n_snp = 0
    ix = {"SeqID": 0, "refPos": 1, "refStrand": 2, "seqContext": 19}
    try:
        with open_text(cfg.tab) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("#"):
                    names = line.lstrip("#").split("\t")
                    ix.update({k: names.index(k) for k in ix if k in names})
                    fh_out.write(line + "\t" + "\t".join(cols) + "\n")
                    continue
                if not line.strip() or line.startswith("No significant"):
                    continue
                f = line.split("\t")
                contig, pos, strand = cfg.chr_prefix + f[ix["SeqID"]], int(f[ix["refPos"]]), f[ix["refStrand"]]
                gid, gname, gtype, region, meta = model.classify(contig, pos, strand)
                ctx = f[ix["seqContext"]] if len(f) > ix["seqContext"] else ""
                mot = motif_class(ctx, motifs) if ctx else "other"
                row = [gid, gname, gtype, region, "." if meta is None else f"{meta:.3f}", mot]
                if known:
                    k = known.overlaps(contig, pos, strand)
                    n_known += k
                    row.append("1" if k else "0")
                if snps:
                    s = snps.at(contig, pos)
                    n_snp += s
                    row.append("1" if s else "0")
                flagged = False
                if struct and summ:
                    row += struct_columns(svals[n], struct)
                    summ.add(svals[n], gtype if region != "intergenic" else "intergenic", sbg[n])
                    flagged = svals[n] is not None and svals[n] < struct.max_unpaired
                fh_out.write(line + "\t" + "\t".join(row) + "\n")
                n += 1
                regions[region] += 1
                motif_n[mot] = motif_n.get(mot, 0) + 1
                if not flagged:
                    motif_u[mot] = motif_u.get(mot, 0) + 1
                if meta is not None:
                    b = min(int(meta * META_BINS), 3 * META_BINS - 1)
                    meta_h[b] += 1
                    meta_vals.append(meta)
                if region != "intergenic":
                    types[gtype] = types.get(gtype, 0) + 1
                    type_genes.setdefault(gtype, set()).add(gid)
                    type_region[(gtype, region)] = type_region.get((gtype, region), 0) + 1
                ctx_seq = read_context(ctx, flank) if ctx else None
                if ctx_seq is None and fa is not None:
                    ctx_seq = _genome_context(fa, f[ix["SeqID"]], pos, strand, flank)
                if ctx_seq:
                    for i, ch in enumerate(ctx_seq):
                        if ch in "ACGT":
                            logo[i, "ACGT".index(ch)] += 1
                            if not flagged:
                                logo_u[i, "ACGT".index(ch)] += 1
    finally:
        if out:
            out.close()
    res = {"sites": n, "regions": regions, "motifs": motif_n, "metagene": meta_h, "meta_vals": meta_vals,
           "logo": logo, "logo_offsets": list(range(-flank, flank + 1)), "types": types,
           "type_genes": {k: len(v) for k, v in type_genes.items()}, "type_region": type_region,
           "known": n_known if known else None, "snp": n_snp if snps else None,
           "structure": summ, "logo_unflagged": logo_u if struct else None, "motifs_unflagged": motif_u}
    if cfg.summary:
        res["files"] = write_summary(cfg.summary, res, bool(cfg.no_plots))
    return res


BIOTYPE_TOP = 10


def biotype_table(res: dict) -> list[tuple[str, int, int]]:
    """(biotype, sites, genes with sites) of the sites in genes, most sites first."""
    return sorted(((t, c, res["type_genes"].get(t, 0)) for t, c in res["types"].items()), key=lambda r: -r[1])


def write_summary(prefix: str, res: dict, no_plots: bool = False) -> dict[str, str]:
    """``<prefix>_annot_stats.tsv``, ``_annot_hist.tsv``, ``_logo_pfm.tsv``, ``_annot_stats.png``, ``_logo.png``."""
    n = res["sites"]
    rep = Report("merantk annotate summary")
    rep.section("Sites")
    rep.add("sites", n)
    rep.section("Region of the site")
    for r in REGIONS:
        rep.add(r, res["regions"][r], n or None, 1)
    coding = sum(res["regions"][r] for r in ("CDS", "5'UTR", "3'UTR"))
    bio = biotype_table(res)
    genic = sum(c for _, c, _ in bio)
    if bio:
        rep.section("Gene biotype of the sites (sites in genes; sites / genes with sites)")
        for t, c, g in bio:
            rep.add(f"{t} sites", c, genic or None, 1)
            rep.add(f"{t} genes", g, None, 2)
    rep.section("Motif")
    for m, c in sorted(res["motifs"].items(), key=lambda kv: -kv[1]):
        rep.add(m, c, n or None, 1)
    if res["known"] is not None or res["snp"] is not None:
        rep.section("Known sites and variants")
        if res["known"] is not None:
            rep.add("sites overlapping known sites", res["known"], n or None, 1)
        if res["snp"] is not None:
            rep.add("sites overlapping a SNP", res["snp"], n or None, 1)
    if res.get("structure"):
        res["structure"].report(rep, n)
        lu = res["logo_unflagged"]
        if lu.sum():
            rep.add("sites without struct_flag (logo, motifs of the sites not in a stable structure)",
                    int(lu[len(lu) // 2].sum()), n or None, 1)
            rep.add("information content at position 0, without flagged sites (bits)",
                    float(L.information(lu)[len(lu) // 2]))
    if coding:
        rep.section("mRNA position (sites in mRNA)")
        for k, name in enumerate(("5'UTR", "CDS", "3'UTR")):
            rep.add(name, int(res["metagene"][k * META_BINS:(k + 1) * META_BINS].sum()), coding, 1)
    logo = res["logo"]
    if logo.sum():
        rep.section("Sequence context (site base at position 0)")
        rep.add("sites with context", int(logo[len(logo) // 2].sum()), n or None, 1)
        rep.add("information content at position 0 (bits)", float(L.information(logo)[len(logo) // 2]))
    top = bio[:BIOTYPE_TOP]
    hist = {
        "region": [(r, res["regions"][r]) for r in REGIONS],
        "biotype": [(t, c) for t, c, _ in top] + ([("other", sum(c for _, c, _ in bio[BIOTYPE_TOP:]))]
                                                  if len(bio) > BIOTYPE_TOP else []),
        "metagene": [(f"{i / META_BINS:.2f}", int(v)) for i, v in enumerate(res["metagene"])],
        "motif": sorted(res["motifs"].items(), key=lambda kv: -kv[1]),
    }
    dens = metagene_density(res["meta_vals"])
    if dens is not None:
        hist["metagene_density"] = [(f"{x:.3f}", float(y)) for x, y in zip(*dens, strict=True)]
    if res.get("structure"):
        hist.update(res["structure"].hists())
        hist["motif_unflagged"] = sorted(res["motifs_unflagged"].items(), key=lambda kv: -kv[1])
        for k, b in enumerate("ACGU"):
            hist[f"logo_unflagged_{b}"] = [(off, int(res["logo_unflagged"][i][k]))
                                           for i, off in enumerate(res["logo_offsets"])]
    for k, b in enumerate("ACGU"):
        hist[f"logo_{b}"] = [(off, int(logo[i][k])) for i, off in enumerate(res["logo_offsets"])]
    files = {"stats": rep.write_tsv(prefix + "_annot_stats.tsv"),
             "hist": P.write_hist(prefix + "_annot_hist.tsv", hist)}
    if logo.sum():
        files["logo_pfm"] = L.write_pfm(prefix + "_logo_pfm.tsv", logo, res["logo_offsets"])
    lu = res.get("logo_unflagged")
    if lu is not None and lu.sum():
        files["logo_unflagged_pfm"] = L.write_pfm(prefix + "_logo_unflagged_pfm.tsv", lu, res["logo_offsets"])
    if not no_plots:
        png = _plot(prefix + "_annot_stats.png", res)
        if png:
            files["plot"] = png
        lp = _plot_logo(prefix + "_logo.png", res)
        if lp:
            files["logo"] = lp
        if lu is not None:
            lp = _plot_logo(prefix + "_logo_unflagged.png", res, "logo_unflagged",
                            "Sequence logo of the m5C sites not in a stable structure")
            if lp:
                files["logo_unflagged"] = lp
    return files


def _plot_logo(path: str, res: dict, key: str = "logo", heading: str = "Sequence logo of the m5C sites") -> str | None:
    plt = P.pyplot()
    counts = res[key]
    if plt is None or not counts.sum():
        return None
    fig, ax = plt.subplots(figsize=(max(4.5, 0.55 * len(counts)), 3), dpi=110, layout="constrained")
    fig.patch.set_facecolor(P.SURFACE)
    P.style(ax)
    L.draw_logo(ax, counts, res["logo_offsets"], heading, f"{int(counts[len(counts) // 2].sum()):,} sites")
    return P.save(fig, path)


def _plot(path: str, res: dict) -> str | None:
    plt = P.pyplot()
    if plt is None or not res["sites"]:
        return None
    summ = res.get("structure")
    mosaic = [["reg", "bio"], ["meta", "dens"], ["logo", "bioreg"]] + ([["struct", "structbio"]] if summ else [])
    fig, ax = P.figure(plt, mosaic, "Annotation of the sites", (12, 10.5 + (3.5 if summ else 0)), [1] * len(mosaic))
    if summ:
        summ.plot_hist(ax["struct"])
        summ.plot_groups(ax["structbio"])
    items = [(r, 100.0 * res["regions"][r] / res["sites"]) for r in REGIONS if res["regions"][r]]
    P.hbars(ax["reg"], items, "Region of the sites", "% of sites")

    # biotypes: sites in genes, top N and the rest
    bio = biotype_table(res)
    genic = sum(c for _, c, _ in bio)
    top = bio[:BIOTYPE_TOP]
    rest = sum(c for _, c, _ in bio[BIOTYPE_TOP:])
    bitems = [(f"{t} ({g:,} genes)", 100.0 * c / genic) for t, c, g in top]
    if rest:
        bitems.append(("other", 100.0 * rest / genic))
    P.hbars(ax["bio"], bitems, "Gene biotype of the sites", f"{genic:,} sites in genes, % of sites")

    # region by biotype (top 5 biotypes + other), % of the sites of the biotype
    a = ax["bioreg"]
    top5 = [t for t, _, _ in bio[:5]]
    if top5:
        names = top5 + (["other"] if len(bio) > 5 else [])
        regs = [r for r in REGIONS if r != "intergenic"]
        mat = np.zeros((len(names), len(regs)))
        for (t, r), c in res["type_region"].items():
            mat[names.index(t) if t in top5 else len(names) - 1, regs.index(r)] += c
        tot = np.maximum(mat.sum(axis=1), 1)
        left = np.zeros(len(names))
        y = np.arange(len(names))[::-1]
        for k, r in enumerate(regs):
            w = 100.0 * mat[:, k] / tot
            a.barh(y, w, left=left, height=0.62, color=P.SERIES[k] if r != "ncRNA_exon" else P.SERIES[3],
                   edgecolor=P.SURFACE, linewidth=2, label=r)
            left += w
        a.set_yticks(y, names, fontsize=8, color=P.INK)
        a.grid(axis="y", visible=False)
        a.set_xlim(0, 100)
        a.xaxis.set_major_formatter(lambda x, _: f"{x:.0f}%")
        a.legend(ncol=5, fontsize=7, frameon=False, labelcolor=P.INK, loc="upper left", bbox_to_anchor=(0, -0.12),
                 handlelength=1, columnspacing=1)
        P.title(a, "Region of the sites by gene biotype")
    else:
        P.empty(a, "no sites in genes")

    # metagene histogram with the density curve (sites per bin)
    a = ax["meta"]
    dens = metagene_density(res["meta_vals"])
    if res["metagene"].sum():
        x = np.arange(res["metagene"].size) / META_BINS
        a.bar(x, res["metagene"], width=1 / META_BINS, align="edge", color=P.SERIES[0], alpha=0.55)
        if dens is not None:
            a.plot(dens[0], dens[1] * res["metagene"].sum() / META_BINS, color=P.SERIES[1], lw=2)
        for xv in (1, 2):
            a.axvline(xv, color=P.INK2, lw=1, ls=":")
        a.set_xticks([0.5, 1.5, 2.5], ["5'UTR", "CDS", "3'UTR"])
        a.grid(axis="x", visible=False)
        a.set_ylabel("sites per bin", fontsize=8, color=P.INK2)
        P.title(a, "Position of the sites along the mRNA", f"{int(res['metagene'].sum()):,} sites in mRNA")
    else:
        P.empty(a, "no sites in mRNA")
    a = ax["dens"]
    if dens is not None:
        a.fill_between(dens[0], dens[1], color=P.SERIES[1], alpha=0.25)
        a.plot(dens[0], dens[1], color=P.SERIES[1], lw=2)
        for xv in (1, 2):
            a.axvline(xv, color=P.INK2, lw=1, ls=":")
        a.set_xticks([0.5, 1.5, 2.5], ["5'UTR", "CDS", "3'UTR"])
        a.set_xlim(0, 3)
        a.set_ylim(bottom=0)
        a.grid(axis="x", visible=False)
        a.set_ylabel("density", fontsize=8, color=P.INK2)
        P.title(a, "Density of the m5C sites along the mRNA", "kernel density, reflected at the ends")
    else:
        P.empty(a, "too few sites in mRNA for a density")
    a = ax["logo"]
    if res["logo"].sum():
        L.draw_logo(a, res["logo"], res["logo_offsets"], "Sequence logo",
                    f"{int(res['logo'][len(res['logo']) // 2].sum()):,} sites")
    else:
        P.empty(a, "no sequence context (use --seq-context in the call or --genome)")
    return P.save(fig, path)
