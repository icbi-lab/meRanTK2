"""Annotate meRanCall/meRanCompare results or BED regions with GFF3/GTF features
(formerly meRanAnnotate.pl).

Overlaps are found with an interval index (sorted starts + running maximum of the ends), so all
overlapping features are reported, including nested ones.
"""

from __future__ import annotations

import bisect
import logging
import re
import sys
from dataclasses import dataclass, field

from ..core.io import open_text

log = logging.getLogger("merantk.annotate")

SUPPORTED_GFF = ("gene", "mRNA", "transcript", "ncRNA", "rRNA", "tRNA", "exon", "intron", "CDS")
SUPPORTED_GTF = ("gene", "transcript", "exon", "intron", "CDS", "UTR")
DEFAULT_GFF = "gene|mRNA|transcript|ncRNA"
DEFAULT_GTF = "gene|transcript"
DIST_HEADER = ["5' end", "3' ends", "5' to 3'", "3' to 5'", "center to 5'", "center to 3'"]


@dataclass
class AnnotateConfig:
    gff: str = ""
    tab: str | None = None
    bed: str | None = None
    gtf: bool = False
    features: str = ""
    expand: bool = False
    out: str | None = None
    chr_prefix: str = ""
    chr_prefix_gff: str = ""
    report_dist: bool = False
    relative_dist: bool = False
    classify: bool = False  # gene, region, metagene position and motif of the sites (classify.py)
    motifs: str = ""
    snp_vcf: str = ""
    known_sites: str = ""
    summary: str = ""
    structure: int = 0  # local folding window W (ViennaRNA, structure.py); 0: off
    struct_span: int = 100
    struct_temp: float = 60.0
    struct_salt: float = 0.0  # 0: ViennaRNA default
    struct_max_unpaired: float = 0.2
    struct_background: int = 0  # control Cs per site (expected flag rate)
    struct_bg_window: int = 1000
    parallel: int = 1
    genome: str = ""
    no_plots: bool = False
    logo_flank: int = 5  # +- bases of the sequence logo


@dataclass
class FeatureIndex:
    starts: list[int] = field(default_factory=list)
    ends: list[int] = field(default_factory=list)
    pmax: list[int] = field(default_factory=list)
    strands: list[str] = field(default_factory=list)
    names: list[str] = field(default_factory=list)

    def build(self, recs: list[tuple[int, int, str, str]]) -> None:
        recs.sort()
        self.starts = [r[0] for r in recs]
        self.ends = [r[1] for r in recs]
        self.strands = [r[2] for r in recs]
        self.names = [r[3] for r in recs]
        m = -1
        self.pmax = []
        for e in self.ends:
            m = max(m, e)
            self.pmax.append(m)

    def overlaps(self, qs: int, qe: int, strand: str) -> list[int]:
        """Indices of features overlapping the closed 1-based interval [qs, qe]."""
        i = bisect.bisect_right(self.starts, qe) - 1
        hits = []
        while i >= 0 and self.pmax[i] >= qs:
            if self.ends[i] >= qs and (strand == "." or self.strands[i] == strand):
                hits.append(i)
            i -= 1
        hits.reverse()
        return hits


def _attrs(s: str, gtf: bool) -> dict[str, str]:
    d = {}
    for kv in re.split(r";\s?", s.strip()):
        if not kv:
            continue
        k, sep, v = kv.partition(" " if gtf else "=")
        if sep:
            d[k.strip()] = v.strip().strip('"')
    return d


def read_features(path: str, features: list[str], gtf: bool, prefix: str = "") -> dict[str, dict[str, FeatureIndex]]:
    recs: dict[str, dict[str, list]] = {}
    fset = set(features)
    warned = False
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in fset:
                continue
            a = _attrs(f[8], gtf)
            if gtf:
                name = a.get("transcript_id") or a.get("gene_name") or a.get("gene_id")
            elif f[2] in ("exon", "intron"):
                name = a.get("transcript_id") or a.get("gene") or a.get("Name")
            else:
                name = a.get("Name") or a.get("gene")
            if not name:
                if not warned:
                    log.warning("No tag/value pair found for %s:%s-%s ... not a %s file?", f[0], f[3], f[4],
                                "GTF" if gtf else "GFF3")
                    warned = True
                continue
            recs.setdefault(prefix + f[0], {}).setdefault(f[2], []).append((int(f[3]), int(f[4]), f[6], name))
    idx: dict[str, dict[str, FeatureIndex]] = {}
    for c, per in recs.items():
        idx[c] = {}
        for feat, lst in per.items():
            fi = FeatureIndex()
            fi.build(lst)
            idx[c][feat] = fi
    return idx


def calc_dist(q: tuple[int, int], m: tuple[int, int], strand: str, relative: bool) -> list[str]:
    """Distances between query and feature ends (meRanAnnotate.pl:calcDist)."""
    five, three = (1, 0) if strand == "-" else (0, 1)
    lf = 100 / (m[1] - m[0] + 1) if relative else 1
    qc = (q[five] + q[three]) // 2
    vals = [abs(q[five] - m[five]), abs(m[three] - q[three]), abs(m[three] - q[five]), abs(q[three] - m[five]),
            abs(qc - m[five]), abs(m[three] - qc)]
    out = []
    for v in vals:
        v = v * lf
        if relative:
            out.append(f"{v:.3f}" if 0 <= v <= 100 else ".")
        else:
            out.append(str(v))
    return out


def run_annotate(cfg: AnnotateConfig) -> int:
    if cfg.structure and not cfg.classify:
        if not cfg.tab or cfg.gff:
            raise ValueError("--structure annotates a table (--tab) alone, without --gff, or together with "
                             "--classify")
        from .structure import annotate_structure

        return annotate_structure(cfg)["sites"]
    if not cfg.gff or bool(cfg.tab) == bool(cfg.bed):
        raise ValueError("Specify a GFF3/GTF file and either a meRanCall/meRanCompare (--tab) or a BED (--bed) file")
    supported = SUPPORTED_GTF if cfg.gtf else SUPPORTED_GFF
    feats = []
    for f in (cfg.features or (DEFAULT_GTF if cfg.gtf else DEFAULT_GFF)).split("|"):
        if f not in supported:
            log.warning("%s is not supported", f)
            continue
        feats.append(f)
    if not feats:
        raise ValueError("Not enough features to search for")
    if cfg.classify:
        if not cfg.tab:
            raise ValueError("--classify needs a meRanCall/meRanCompare table (--tab)")
        if not cfg.gtf:
            raise ValueError("--classify needs a GTF annotation (--gtf)")
        from .classify import classify_table

        return classify_table(cfg)["sites"]
    if cfg.report_dist:
        cfg.expand = True
    index = read_features(cfg.gff, feats, cfg.gtf, cfg.chr_prefix_gff)
    out = open(cfg.out, "w") if cfg.out else sys.stdout
    header = None
    missing: set[str] = set()
    n = 0
    try:
        with open_text(cfg.tab or cfg.bed) as fh:  # type: ignore[arg-type]
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("#"):
                    if header is None:
                        header = line
                        h = header + "\t" + ";".join(sorted(feats))
                        if cfg.report_dist:
                            h += "\t" + "\t".join(DIST_HEADER)
                        out.write(h + "\n")
                    continue
                if not line.strip() or line.startswith("No significant"):
                    continue
                f = line.split("\t")
                chrom = cfg.chr_prefix + f[0]
                try:
                    if cfg.tab:
                        p = int(f[1])
                        qs, qe, strand = p, p, f[2] if len(f) > 2 else "."
                        qrange = (p - 1, p)
                    else:
                        s0, e0 = int(f[1]), int(f[2])
                        qs, qe, strand = s0 + 1, e0, f[5] if len(f) > 5 else "."
                        qrange = (s0, e0)
                except ValueError:
                    raise ValueError(f"This does not look like a {'meRanTK result' if cfg.tab else 'BED'} file: "
                                     f"{cfg.tab or cfg.bed}") from None
                if strand not in ("+", "-", "."):
                    raise ValueError(f"strand can not be {strand}")
                hits: dict[str, list[tuple[str, list[str]]]] = {}
                per = index.get(chrom)
                if per is None:
                    missing.add(chrom)
                else:
                    for feat, fi in per.items():
                        for i in fi.overlaps(qs, qe, strand):
                            d = calc_dist(qrange, (fi.starts[i], fi.ends[i]), strand, cfg.relative_dist) \
                                if cfg.report_dist else []
                            hits.setdefault(feat, []).append((fi.names[i], d))
                if not cfg.expand:
                    if hits:
                        s = "".join(f"{k}:{','.join(sorted(n for n, _ in hits[k]))};" for k in sorted(hits))
                    else:
                        s = f"{'|'.join(feats)}:no_feature;"
                    out.write(f"{line}\t{s}\n")
                else:
                    for feat in feats:
                        hits.setdefault(feat, [("no_feature", ["."] * 6 if cfg.report_dist else [])])
                    for k in sorted(hits):
                        for name, d in sorted(hits[k], key=lambda x: x[0]):
                            extra = ("\t" + "\t".join(d or ["."] * 6)) if cfg.report_dist else ""
                            out.write(f"{line}\t{k}:{name}{extra}\n")
                n += 1
    finally:
        if cfg.out:
            out.close()
    for c in sorted(missing):
        log.warning("Chromosome/SeqFeature not found in GFF3/GTF: %s", c)
    return n
