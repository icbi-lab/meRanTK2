"""m5C (bisulfite) and Aza-IP methylation calling from aligned reads (formerly meRanCall.pl).

Work is split into regions (default 2 Mb) which are processed in parallel. Every worker
gathers the reads of its region, counts bases with the numba kernel in :mod:`.pileup`,
classifies the positions and returns compact candidate records. Statistics, FDR control
and output writing happen in the parent, in genomic order, so results are deterministic.
"""

from __future__ import annotations

import logging
import math
import os
import sys
from collections.abc import Iterator
from dataclasses import dataclass, field

import numpy as np
import pysam
from numba import njit

from ..core import plots as P
from ..core import stats as st
from ..core.bam import mapped_counts, sam_to_sorted_bam
from ..core.fmt import e3, e6, f3, f5, perl_num
from ..core.io import ensure_dir, open_text
from ..core.procpool import ordered_map
from ..core.report import Report
from .pileup import BASES, FILTER_FLAGS, NC_HIST, C, CountParams, G, T, count_region, encode, gather_reads

log = logging.getLogger("merantk.call")

REGIONSIZE = 2_000_000
STATE_NAMES = ["M", "MV", "V", "UV"]
ST_M, ST_MV, ST_V, ST_UV = 0, 1, 2, 3
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
_MCB_ORDER = [0, 1, 2, 4, 3]  # alphabetical: A C G N T


@dataclass
class CallConfig:
    bam: str
    fasta: str
    out: str | None = None
    procs: int = 1
    regions_bed: str | None = None
    gtf: str | None = None
    chr_prefix: str = ""
    fskip5: int = 0
    fskip3: int = 0
    rskip5: int = 0
    rskip3: int = 0
    qs_offset: int = 33
    read_len: int | None = None  # None: estimate from the BAM file (per mate)
    read_len2: int | None = None  # mate 2; None: same as read_len (or estimated)
    read_dir: str = "auto"  # auto: from the meRanTK BAM header comment, else fr
    c_cutoff: int = 3
    c_count: str = "read"  # "read": Cs in the read; "ref": unconverted Cs of the reference Cs covered by the read
    read_nonconv_alpha: float | None = None  # per read binomial non-conversion test (replaces c_cutoff)
    sites: str | None = None  # --counts-only: tab file SeqID, refPos, refStrand
    counts_only: bool = False
    gene_cr_table: str | None = None  # gene conversion rates of a previous run (for --counts-only)
    local_bg: int = 0  # window (+- bases) for the local non-conversion background; 0: off
    local_bg_min: int = 20  # minimum C+T observations on reference Cs in the window
    c_cluster_n: int = 0  # drop reads with >= n unconverted Cs within c_cluster_w reference bases
    c_cluster_w: int = 0
    nonconv_p0: float | None = None  # per read non-conversion rate (estimated or set), see estimate_nonconv
    kmax: np.ndarray | None = None  # kmax[n]: reads with >= kmax[n] unconverted of n reference Cs are dropped
    min_meth_rate: float = 0.2
    min_mut_rate: float = 0.8
    min_base_q: int = 30
    min_cov: int = 20
    min_c: int = 3
    snr: float = 0.9
    max_dup: int = 0
    fisher: bool = False
    fdr: float | None = None
    fdr_rate: bool = False
    conversion_rate: float | None = None
    calc_conv_rate: bool = False
    gene_conv_rate: bool = False
    control_seq_ids: list[str] = field(default_factory=list)
    exclude_seq_ids: list[str] = field(default_factory=list)
    error_interval: float = 0.0
    report_up: bool = False
    gref: bool = False
    tref: bool = False
    narrow_peak: bool = False
    bed63: bool = False
    seq_context: int = 0
    have_zg: bool = False
    no_plots: bool = False
    aza: bool = False
    legacy_binom: bool = False
    legacy_pileup: bool = False  # emulate samtools 0.1.x deletion handling and the old 3' skip off-by-one
    region_size: int = REGIONSIZE


class CallError(Exception):
    pass


# --------------------------------------------------------------------------- genes (GTF)


@dataclass
class GeneTable:
    """Genes ('gene' features of a GTF) organised for position lookups."""

    names: list[str]
    # contig -> strand(0/1) -> (starts, ends, prefix_max_end, gene_idx), 1-based closed intervals
    index: dict[str, list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]


def read_gtf_genes(path: str) -> GeneTable:
    per: dict[str, list[list[tuple[int, int, int]]]] = {}
    names: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            strand = 0 if f[6] == "+" else 1 if f[6] == "-" else -1
            if strand < 0:
                continue
            gid = ""
            for kv in f[8].split(";"):
                kv = kv.strip()
                if kv.startswith("gene_id "):
                    gid = kv[8:].strip().strip('"')
                    break
            per.setdefault(f[0], [[], []])[strand].append((int(f[3]), int(f[4]), len(names)))
            names.append(gid)
    index: dict[str, list] = {}
    for contig, strands in per.items():
        index[contig] = []
        for recs in strands:
            recs.sort()
            starts = np.array([r[0] for r in recs], dtype=np.int64)
            ends = np.array([r[1] for r in recs], dtype=np.int64)
            pmax = np.maximum.accumulate(ends) if len(ends) else ends
            idx = np.array([r[2] for r in recs], dtype=np.int64)
            index[contig].append((starts, ends, pmax, idx))
    return GeneTable(names, index)


@njit(cache=True)
def _gene_lookup(starts, ends, pmax, gidx, positions):
    """Index of the gene with the largest start containing each (1-based) position, else -1."""
    out = np.full(positions.shape[0], -1, dtype=np.int64)
    for j in range(positions.shape[0]):
        p = positions[j]
        # rightmost start <= p
        lo = 0
        hi = starts.shape[0]
        while lo < hi:
            mid = (lo + hi) >> 1
            if starts[mid] <= p:
                lo = mid + 1
            else:
                hi = mid
        i = lo - 1
        while i >= 0 and pmax[i] >= p:
            if ends[i] >= p:
                out[j] = gidx[i]
                break
            i -= 1
    return out


def gene_lookup(genes: GeneTable | None, contig: str, strand: int, positions: np.ndarray) -> np.ndarray:
    if genes is None or contig not in genes.index or positions.size == 0:
        return np.full(positions.shape[0], -1, dtype=np.int64)
    s, e, pm, gi = genes.index[contig][strand]
    if s.size == 0:
        return np.full(positions.shape[0], -1, dtype=np.int64)
    return _gene_lookup(s, e, pm, gi, positions.astype(np.int64))


# --------------------------------------------------------------------------- regions


def read_bed_regions(path: str, chr_prefix: str = "") -> dict[str, list[tuple[int, int]]]:
    """Read a BED file, returns merged 0-based half-open intervals per chromosome."""
    regs: dict[str, list[tuple[int, int]]] = {}
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            try:
                s, e = int(f[1]), int(f[2])
            except (IndexError, ValueError):
                raise CallError(f"This does not look like a BED file: {path}") from None
            if e < s:
                raise CallError(f"This does not look like a BED file: {path}")
            regs.setdefault(chr_prefix + f[0], []).append((s, e))
    for c, iv in regs.items():
        iv.sort()
        merged: list[tuple[int, int]] = []
        for s, e in iv:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        regs[c] = merged
    return regs


def iter_chunks(regions: list[tuple[str, int, int]], size: int) -> Iterator[tuple[str, int, int]]:
    for contig, s, e in regions:
        pos = s
        while pos < e:
            yield contig, pos, min(e, pos + size)
            pos += size


# --------------------------------------------------------------------------- worker

_W: dict = {}


def _init_worker(cfg: CallConfig, genes: GeneTable | None) -> None:
    _W.clear()
    _W["cfg"] = cfg
    _W["genes"] = genes
    _W["bam"] = pysam.AlignmentFile(cfg.bam, "rb")
    _W["fa"] = pysam.FastaFile(cfg.fasta)
    _W["params"] = CountParams(
        min_bq=cfg.min_base_q,
        qs_offset=0 if cfg.qs_offset == 33 else 31,
        max_dup=cfg.max_dup,
        c_cutoff=cfg.c_cutoff,
        gref=cfg.gref,
        read_dir_fr=cfg.read_dir == "fr",
        fskip5=cfg.fskip5,
        fskip3=cfg.fskip3,
        rskip5=cfg.rskip5,
        rskip3=cfg.rskip3,
        read_len=cfg.read_len or 0,
        read_len2=cfg.read_len2 or cfg.read_len or 0,
        aza=cfg.aza,
        legacy_del=cfg.legacy_pileup,
        legacy_edge=cfg.legacy_pileup,
        ref_mode=cfg.c_count == "ref",
        kmax=cfg.kmax,
        clus_n=cfg.c_cluster_n,
        clus_w=cfg.c_cluster_w,
    )


def _context(refseq: str, rel: int, sc: int) -> str:
    left = max(0, rel - sc)
    right = min(len(refseq), rel + sc + 1)
    return refseq[left:rel].lower() + refseq[rel] + refseq[rel + 1:right].lower()


def _flank_counts(contig: str, a: int, b: int, clen: int, bam, fa, params) -> np.ndarray:
    """Counts (a, b) of the flank ``[a, b)`` as ``cnt[:, strand, base]``; empty array if the flank is empty."""
    a = max(a, 0)
    b = min(b, clen)
    if b <= a:
        return np.zeros((0, 2, 5), np.int32)
    names: dict[str, int] = {}
    batch = gather_reads(bam, contig, a, b, track_dups=params.max_dup > 0, max_dup=params.max_dup,
                         want_gene=False, gene_names=names)
    if batch.n == 0:
        return np.zeros((b - a, 2, 5), np.int32)
    ref = encode(fa.fetch(contig, a, b).upper())
    ref_ext, ext_start = None, 0
    if params.per_read_ref:
        ext_start = max(0, min(a, int(batch.start.min())))
        ref_ext = encode(fa.fetch(contig, ext_start, min(clen, max(b, batch.max_end))).upper())
    return count_region(batch, ref, a, b, params, ref_ext, ext_start)[1]


def _local_nonconv(cnt, cntL, cntR, s, rb_ext, W, min_obs, aza) -> np.ndarray:
    """Local non-conversion rate per chunk position on strand ``s``: C / (C + converted) over the
    reference Cs within +-W bases of the position, the position itself excluded; NaN with fewer than
    ``min_obs`` observations. ``rb_ext``: strand oriented reference of flank, chunk, flank."""
    wn, wd = _local_counts(cnt, cntL, cntR, s, rb_ext, W, aza)
    out = np.full(wn.shape[0], np.nan)
    ok = wd >= min_obs
    out[ok] = wn[ok] / wd[ok]
    return out


def _local_counts(cnt, cntL, cntR, s, rb_ext, W, aza) -> tuple[np.ndarray, np.ndarray]:
    """Unconverted Cs and all observations (C + converted) over the reference Cs within +-W bases of
    each chunk position on strand ``s``, the position itself excluded (see _local_nonconv)."""
    conv = G if aza else T
    c_ext = np.concatenate([cntL[:, s, C], cnt[:, s, C], cntR[:, s, C]]).astype(np.int64)
    o_ext = np.concatenate([cntL[:, s, conv], cnt[:, s, conv], cntR[:, s, conv]]).astype(np.int64)
    isc = rb_ext == C
    num = np.where(isc, c_ext, 0)
    den = np.where(isc, c_ext + o_ext, 0)
    cn = np.concatenate([[0], np.cumsum(num)])
    cd = np.concatenate([[0], np.cumsum(den)])
    j = np.arange(cnt.shape[0]) + cntL.shape[0]
    lo = np.maximum(j - W, 0)
    hi = np.minimum(j + W + 1, num.shape[0])
    return cn[hi] - cn[lo] - num[j], cd[hi] - cd[lo] - den[j]


INTERGENIC = "*intergenic*"  # row of the gene conversion rate table for Cs outside of genes


COV_HIST = 1000  # coverage histogram of reference Cs (last bin: >= COV_HIST)


def process_chunk(chunk: tuple[str, int, int]) -> dict:
    """Count, classify and collect candidate sites of one region (runs in a worker)."""
    contig, cs, ce = chunk
    cfg: CallConfig = _W["cfg"]
    genes: GeneTable | None = _W["genes"]
    bam = _W["bam"]
    fa = _W["fa"]
    sc = cfg.seq_context
    clen = fa.get_reference_length(contig)
    fs = max(0, cs - sc)
    fe = min(clen, ce + sc)
    refflank = fa.fetch(contig, fs, fe).upper()
    off = cs - fs
    ref_codes = encode(refflank[off:off + (ce - cs)])

    gene_names: dict[str, int] = {}
    batch = gather_reads(bam, contig, cs, ce, track_dups=cfg.max_dup > 0, max_dup=cfg.max_dup,
                         want_gene=cfg.have_zg, gene_names=gene_names)
    res: dict = {"contig": contig, "stats": dict.fromkeys(
        ("refC", "methCT", "methCG", "methC", "refCanalyzed", "methCTanalyzed", "methCanalyzed"), 0)}
    res["wrong_dir"] = 0
    res["dups"] = 0
    res["cands"] = None
    res["gene_cr"] = None
    res["rstat"] = np.zeros(11, np.int64)
    res["nchist"] = np.zeros((NC_HIST + 1, NC_HIST + 1), np.int64)
    res["chist"] = np.zeros(COV_HIST + 1, np.int64)
    if batch.n == 0:
        return res
    params = _W["params"]
    ref_ext, ext_start = None, 0
    if params.per_read_ref:
        # the per read conversion is judged on the whole read: reads crossing the region edges get
        # the same reference Cs here as in the neighbouring region
        ext_start = max(0, min(cs, int(batch.start.min())))
        ext_end = min(clen, max(ce, batch.max_end))
        ref_ext = encode(fa.fetch(contig, ext_start, ext_end).upper())
    cov, cnt, gene_last, is_dup, wrong, rstat, nchist = count_region(batch, ref_codes, cs, ce, params,
                                                                     ref_ext, ext_start)
    res["rstat"] = rstat
    res["nchist"] = nchist
    if cfg.local_bg > 0:
        W = cfg.local_bg
        cntL = _flank_counts(contig, cs - W, cs, clen, bam, fa, params)
        cntR = _flank_counts(contig, ce, ce + W, clen, bam, fa, params)
        es, ee = cs - cntL.shape[0], ce + cntR.shape[0]
        ref_e = encode(fa.fetch(contig, es, ee).upper())
    res["wrong_dir"] = int(wrong)
    if is_dup.any() and batch.qnames is not None:
        res["dups"] = len({batch.qnames[i] for i in np.flatnonzero(is_dup)})
    gene_rev = {v: k for k, v in gene_names.items()}

    aza = cfg.aza
    stats = res["stats"]
    cand_parts = []
    gene_c: dict[int | str, list[int]] = {}
    inter = [0, 0]
    for s in (0, 1) if cfg.gref else (0,):
        cs_counts = cnt[:, s, :]
        tot = cs_counts.sum(axis=1)
        has = tot > 0
        if not has.any():
            continue
        rb = ref_codes if s == 0 else np.where(ref_codes < 4, 3 - ref_codes, 4).astype(np.uint8)
        cC = cs_counts[:, C].astype(np.int64)
        cT = cs_counts[:, T].astype(np.int64)
        cG = cs_counts[:, G].astype(np.int64)
        isC = has & (rb == C)
        stats["refC"] += int(isC.sum())
        res["chist"] += np.bincount(np.minimum(tot[isC], COV_HIST), minlength=COV_HIST + 1)
        if aza:
            stats["methCG"] += int((cC + cG)[isC].sum())
            stats["methC"] += int(cG[isC].sum())
        else:
            stats["methCT"] += int((cC + cT)[isC].sum())
            stats["methC"] += int(cC[isC].sum())

        if cfg.gene_conv_rate and genes is not None:
            idx = np.flatnonzero(isC)
            if idx.size:
                gl = gene_lookup(genes, contig, s, idx + cs + 1)
                ingene = gl >= 0
                for g, c_, ct_ in zip(gl[ingene], cC[idx][ingene], (cC + cT)[idx][ingene], strict=True):
                    acc = gene_c.setdefault(int(g), [0, 0])
                    acc[0] += int(c_)
                    acc[1] += int(ct_)
                inter[0] += int(cC[idx][~ingene].sum())
                inter[1] += int((cC + cT)[idx][~ingene].sum())
        elif cfg.gene_conv_rate and cfg.have_zg:
            # no GTF: use the gene the read was aligned to (meRanT --zg, transcriptome). gene_last holds
            # ids local to this chunk's gene_names/gene_rev; accumulate by the (globally consistent) name.
            idx = np.flatnonzero(isC)
            if idx.size:
                gl = gene_last[idx]
                ingene = gl >= 0
                for g, c_, ct_ in zip(gl[ingene], cC[idx][ingene], (cC + cT)[idx][ingene], strict=True):
                    acc = gene_c.setdefault(gene_rev[int(g)], [0, 0])
                    acc[0] += int(c_)
                    acc[1] += int(ct_)
                inter[0] += int(cC[idx][~ingene].sum())
                inter[1] += int((cC + cT)[idx][~ingene].sum())

        meth = cG if aza else cC
        other = cC if aza else cT
        covt = cov[:, s].astype(np.int64)
        with np.errstate(divide="ignore", invalid="ignore"):
            snr = np.where(covt > 0, tot / np.maximum(covt, 1), 0.0)
        pas = has & (tot >= cfg.min_cov) & (meth >= cfg.min_c) & (snr > cfg.snr)
        if not pas.any():
            continue
        totf = tot.astype(np.float64)

        n = tot.shape[0]
        meth_nr = meth.copy()
        mut_nr = np.zeros(n, np.int64)
        coverage = np.zeros(n, np.int64)
        meth_rate = np.zeros(n)
        mut_rate = np.zeros(n)
        state = np.full(n, -1, np.int8)
        need_stats = np.zeros(n, bool)

        # reference C
        b = pas & (rb == C)
        if b.any():
            stats["refCanalyzed"] += int(b.sum())
            mn = (tot - meth - other)
            cvg = tot - mn
            with np.errstate(divide="ignore", invalid="ignore"):
                mr = np.where(cvg > 0, meth / np.maximum(cvg, 1), 0.0)
                mur = mn / totf
            stats["methCTanalyzed"] += int(other[b].sum())
            stats["methCanalyzed"] += int(meth[b].sum())
            v = b & (mur >= cfg.min_mut_rate) & (mr < cfg.min_meth_rate) & (cvg >= cfg.min_cov)
            m = b & ~v & (mr >= cfg.min_meth_rate) & (cvg >= cfg.min_cov)
            state[v] = ST_V
            state[m] = ST_M
            need_stats |= m
            for arr, val in ((mut_nr, mn), (coverage, cvg), (meth_rate, mr), (mut_rate, mur)):
                arr[b] = val[b]
        # reference neither C nor T (G in Aza mode)
        b = pas & (rb != C) & (rb != (G if aza else T))
        if b.any():
            mn = meth + other
            with np.errstate(divide="ignore", invalid="ignore"):
                mur = mn / totf
                mr = np.where(mn > 0, meth / np.maximum(mn, 1), 0.0)
            mv = b & (mur >= cfg.min_mut_rate) & (mr >= cfg.min_meth_rate) & (mn >= cfg.min_cov)
            uv = b & ~mv & (mur >= cfg.min_mut_rate) & (mr < cfg.min_meth_rate) & (mn >= cfg.min_cov)
            state[mv] = ST_MV
            state[uv] = ST_UV
            need_stats |= mv
            for arr, val in ((mut_nr, mn), (coverage, mn), (meth_rate, mr), (mut_rate, mur)):
                arr[b] = val[b]
        # reference T (m5C mode only)
        if not aza:
            b = pas & (rb == T)
            if b.any():
                with np.errstate(divide="ignore", invalid="ignore"):  # no coverage: NaN, never called
                    mr = cC / totf
                mvt = b & (mr >= cfg.min_meth_rate) & (cC >= cfg.min_cov * 0.5)
                state[mvt] = ST_MV
                meth_rate[b] = mr[b]
                mut_nr[b] = (tot - cT)[b]
                coverage[b] = tot[b]
                mut_rate[b] = -1.0

        report = (state == ST_M) | (state == ST_MV)
        if cfg.report_up:
            report |= (state == ST_V) | (state == ST_UV)
        idx = np.flatnonzero(report)
        if idx.size == 0:
            continue
        # called base(s)
        cc = cs_counts[idx][:, _MCB_ORDER]
        mx = cc.max(axis=1)
        mcb = ["".join("ACGNT"[k] for k in range(5) if row[k] == mxv) for row, mxv in zip(cc, mx, strict=True)]
        ctx = []
        rbs = []
        for i in idx:
            base = BASES[rb[i]]
            rbs.append(base)
            if sc:
                c_ = _context(refflank, off + int(i), sc)
                ctx.append(c_ if s == 0 else c_.translate(_COMP)[::-1])
            else:
                ctx.append(base)
        if cfg.have_zg:
            gn = [gene_rev.get(int(gene_last[i]), "-") for i in idx]
        else:
            gn = ["-"] * idx.size
        if cfg.gene_conv_rate and genes is not None:
            cgene = gene_lookup(genes, contig, s, idx + cs + 1)
        elif cfg.gene_conv_rate and cfg.have_zg:
            cgene = gn  # the gene name is already the accumulation key, see above
        else:
            cgene = np.full(idx.size, -1, np.int64)
        if cfg.local_bg > 0:
            rb_ext = ref_e if s == 0 else np.where(ref_e < 4, 3 - ref_e, 4).astype(np.uint8)
            wn, wd = _local_counts(cnt, cntL, cntR, s, rb_ext, cfg.local_bg, aza)
            wn, wd = wn[idx], wd[idx]
            lnc = np.full(idx.size, np.nan)
            ok = wd >= cfg.local_bg_min
            lnc[ok] = wn[ok] / wd[ok]
        else:
            wn = wd = np.zeros(idx.size, np.int64)
            lnc = np.full(idx.size, np.nan)
        cand_parts.append({
            "pos": idx + cs + 1,
            "strand": np.full(idx.size, s, np.int8),
            "refbase": rbs,
            "cov": tot[idx],
            "meth_nr": meth_nr[idx],
            "meth_rate": meth_rate[idx],
            "mut_nr": mut_nr[idx],
            "mut_rate": mut_rate[idx],
            "coverage": coverage[idx],
            "snr": snr[idx],
            "mcb": mcb,
            "mcbc": mx,
            "state": state[idx],
            "need_stats": need_stats[idx],
            "context": ctx,
            "gene": gn,
            "cgene": cgene,
            "local_nc": lnc,
            "local_c": wn,
            "local_ct": wd,
            # what the site itself added to its gene's (or the intergenic) conversion counts
            "site_c": np.where(isC[idx], cC[idx], 0),
            "site_ct": np.where(isC[idx], (cC + cT)[idx], 0),
        })
    if cand_parts:
        res["cands"] = _merge_parts(cand_parts)
    if cfg.gene_conv_rate:
        res["gene_cr"] = (gene_c, inter)
    return res


def _merge_parts(parts: list[dict]) -> dict:
    out = {}
    for k in parts[0]:
        if isinstance(parts[0][k], list):
            out[k] = [x for p in parts for x in p[k]]
        else:
            out[k] = np.concatenate([p[k] for p in parts])
    order = np.lexsort((out["strand"], out["pos"]))
    for k, v in out.items():
        out[k] = [v[i] for i in order] if isinstance(v, list) else v[order]
    return out


# --------------------------------------------------------------------------- driver


def _prepare_bam(path: str) -> str:
    """BAM input is used as is (indexed if needed). SAM input (meRanTK 1.x output) is converted
    once into ``<name>_sorted.bam``; an existing, newer converted file is reused."""
    root, ext = os.path.splitext(path)
    if ext.lower() == ".sam":
        sorted_bam = root + "_sorted.bam"
        if not (os.path.exists(sorted_bam) and os.path.getmtime(sorted_bam) >= os.path.getmtime(path)
                and os.path.exists(sorted_bam + ".bai")):
            log.info("Converting SAM to sorted BAM %s ...", sorted_bam)
            sam_to_sorted_bam(path)
        return sorted_bam
    if ext.lower() != ".bam":
        raise CallError("invalid file format, please provide either a BAM or a SAM file")
    if not (os.path.exists(path + ".bai") or os.path.exists(root + ".bai") or os.path.exists(path + ".csi")):
        log.info("Indexing BAM ...")
        try:
            pysam.index(path)
        except pysam.SamtoolsError as e:
            raise CallError(f"could not index {path} (is it coordinate sorted?): {e}") from None
    return path


READ_LEN_SAMPLE = 200_000


def estimate_read_length(bam_path: str, max_reads: int = READ_LEN_SAMPLE) -> tuple[int, int]:
    """Estimate the original (untrimmed) read length of mate 1 / single-end reads and of mate 2.

    The longest read (query length plus hard clipped bases) among the first ``max_reads`` primary
    alignments of each mate is taken: trimming only shortens reads, so as long as some reads were
    not trimmed this is the sequenced length. Returns 0 for a mate without reads."""
    best = [0, 0]
    seen = [0, 0]
    total = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            if r.flag & 0x904:  # unmapped, secondary, supplementary
                continue
            m = 1 if (r.flag & 0x1 and r.flag & 0x80) else 0
            if seen[m] < max_reads:
                seen[m] += 1
                n = r.infer_read_length() or 0  # includes hard clipped bases
                if n > best[m]:
                    best[m] = n
            total += 1
            if total >= 2 * max_reads or min(seen) >= max_reads:
                break
    return best[0], best[1]


NONCONV_SAMPLE = 20_000
KMAX_N = 1025  # reads with more reference Cs use the last entry


def estimate_nonconv(cfg: CallConfig, max_reads: int = NONCONV_SAMPLE) -> float:
    """Global per read non-conversion rate: unconverted reference Cs / reference Cs covered by
    aligned bases (quality filtered, strand aware) over a sample of reads. The sample is spread
    over the largest sequences of the BAM file."""
    num = den = 0
    fr = cfg.read_dir == "fr"
    mbq = cfg.min_base_q + (0 if cfg.qs_offset == 33 else 31)  # as in the counting kernel (BAM stores phred)
    with pysam.AlignmentFile(cfg.bam, "rb") as bam, pysam.FastaFile(cfg.fasta) as fa:
        contigs = sorted(((ln, c) for c, ln in zip(bam.references, bam.lengths, strict=True)
                          if c not in cfg.exclude_seq_ids), reverse=True)
        for _, contig in contigs[:10]:
            ref = fa.fetch(contig).upper()
            per = max_reads // min(len(contigs), 10)
            n = 0
            for r in bam.fetch(contig):
                if r.flag & FILTER_FLAGS or not r.cigartuples:
                    continue
                first = not (r.flag & 0x1) or bool(r.flag & 0x40)
                rev = bool(r.flag & 16)
                if cfg.gref:
                    comp = (rev == first) if fr else (rev != first)
                else:
                    if fr and rev == first:
                        continue
                    comp = False
                tgt = "G" if comp else "C"
                seq = r.query_sequence
                qual = r.query_qualities
                if seq is None:
                    continue
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if ref[rp] == tgt and (qual is None or qual[qp] >= mbq):
                        den += 1
                        if seq[qp].upper() == tgt:
                            num += 1
                n += 1
                if n >= per:
                    break
    if den == 0:
        raise CallError("could not estimate the non-conversion rate: no reference Cs covered by the sampled reads")
    return num / den


def nonconv_kmax(p0: float, alpha: float, n_max: int = KMAX_N) -> np.ndarray:
    """kmax[n]: the smallest k with P(X >= k | n reference Cs, non-conversion rate p0) < alpha. A read
    with >= kmax[n] unconverted of its n reference Cs is dropped (kmax[n] >= 1: fully converted
    reads are always kept; kmax[n] = n + 1 when no k can reach significance)."""
    from scipy.stats import binom

    p0 = min(max(p0, 1e-9), 1 - 1e-9)
    kmax = np.empty(n_max, dtype=np.int64)
    for n in range(n_max):
        k = np.arange(0, n + 2)
        pu = binom.sf(k - 1, n, p0)  # P(X >= k)
        ok = np.flatnonzero(pu < alpha)
        kmax[n] = max(1, int(k[ok[0]])) if ok.size else n + 1
    return kmax


def bam_read_dir(bam_path: str) -> str | None:
    """Read orientation recorded by the meRanTK 2 aligners (``@CO meRanTK:read_dir=..``)."""
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for co in bam.header.to_dict().get("CO", []):
            for f in co.split("\t"):
                if f.startswith("meRanTK:read_dir="):
                    return f.split("=", 1)[1]
    return None


def _resolve_read_dir(cfg: CallConfig, out) -> None:
    if cfg.read_dir != "auto":
        return
    rd = bam_read_dir(cfg.bam)
    cfg.read_dir = rd if rd in ("fr", "rf") else "fr"
    src = "BAM header" if rd else "default, no meRanTK header found"
    print(f"Read orientation: {cfg.read_dir} ({src})", file=out)


def _resolve_read_length(cfg: CallConfig, out) -> None:
    """Fill in ``read_len``/``read_len2`` when they were not given (``--read-length auto``).
    The original read length only matters for 3' end skipping, so nothing is estimated without it."""
    if cfg.read_len is not None and cfg.read_len2 is not None:
        return
    if cfg.fskip3 == 0 and cfg.rskip3 == 0:
        cfg.read_len = cfg.read_len or 0
        cfg.read_len2 = cfg.read_len2 or cfg.read_len
        return
    if cfg.read_len is not None:  # one explicit value applies to both mates
        cfg.read_len2 = cfg.read_len
        return
    l1, l2 = estimate_read_length(cfg.bam)
    cfg.read_len = l1 or l2
    cfg.read_len2 = l2 or l1
    msg = f"Original read length estimated from the BAM file: {cfg.read_len}"
    if l2:
        msg = f"Original read lengths estimated from the BAM file: mate 1 {cfg.read_len}, mate 2 {cfg.read_len2}"
    log.info(msg)
    print(msg, file=out)


def _validate(cfg: CallConfig) -> None:
    if cfg.min_meth_rate > 1:
        raise CallError("min methylation rate should be 0 < mr <= 1")
    if cfg.min_mut_rate > 1:
        raise CallError("min mutation rate should be 0 < mutR <= 1")
    if cfg.conversion_rate is not None and cfg.conversion_rate > 1:
        raise CallError("conversion rate should be 0 < cr <= 1")
    if cfg.error_interval > 1:
        raise CallError("error interval should be 0 <= ei <= 1")
    if cfg.fdr is not None and cfg.fdr > 1:
        raise CallError("FDR should be 0 < fdr <= 1")
    if cfg.min_base_q > 41:
        raise CallError("min base quality score should be 0 < mBQ <= 41")
    if cfg.read_dir not in ("fr", "rf", "auto"):
        raise CallError(f"readDir can only be fr or rf, got: {cfg.read_dir}")
    if cfg.qs_offset not in (33, 64):
        raise CallError(f"quality score offset {cfg.qs_offset} is not supported")
    if not os.access(cfg.bam, os.R_OK):
        raise CallError("can not read BAM/SAM file, please provide either a BAM or a SAM file")
    if not os.access(cfg.fasta, os.R_OK):
        raise CallError("can not read FASTA reference file, please provide the FASTA reference "
                        "that was used to create the BAM/SAM file")
    if not cfg.gref and not cfg.tref:
        raise CallError("please specify the type of reference the reads were aligned to: "
                        "transcriptome (--tref) or genome (--gref)")
    if cfg.gref and cfg.tref:
        raise CallError("please specify only one type of reference: --gref | --tref")
    if not cfg.out and not cfg.calc_conv_rate:
        raise CallError("No result file specified")
    if cfg.gene_conv_rate and not cfg.have_zg and not (cfg.gtf and os.access(cfg.gtf, os.R_OK)):
        raise CallError("Can not use gene conversion rate w/o GTF file: please provide --gtf <gtffile>, or "
                        "--zg if the reads were aligned to a transcriptome (meRanT, the ZG tag names the gene)")


def _out_paths(cfg: CallConfig) -> dict[str, str]:
    root = os.path.splitext(cfg.out)[0] if cfg.out else ""
    p = {"res": cfg.out or ""}
    if cfg.fdr:
        p["fdr"] = f"{root}_FDR_{perl_num(cfg.fdr)}.txt"
    if cfg.gref:
        if cfg.bed63:
            p["bed"] = root + ".bed"
            if cfg.fdr:
                p["fdr_bed"] = f"{root}_FDR_{perl_num(cfg.fdr)}.bed"
        if cfg.narrow_peak:
            p["np"] = root + "_narrowPeak.bed"
            if cfg.fdr:
                p["fdr_np"] = f"{root}_FDR_{perl_num(cfg.fdr)}_narrowPeak.bed"
    return {k: os.path.normpath(v) if v else v for k, v in p.items()}


def header(cfg: CallConfig) -> list[str]:
    return HEADER + ["localNC"] if cfg.local_bg > 0 else HEADER


HEADER = [
    "SeqID", "refPos", "refStrand", "refBase", "cov", "C_count", "methRate", "mut_count", "mutRate",
    "CR", "SNR", "CalledBase", "CB_count", "state", "95_CI_lower", "95_CI_upper", "p-value_mState",
    "p-value_mRate", "score", "seqContext", "geneName", "candidateName",
]


def _neglog10(p: float) -> str:
    if p is None or math.isnan(p) or p <= 0:
        return "-1"
    return f"{-math.log10(p):.6e}"


def _strip_txt(path: str) -> str:
    return path[:-4] if path.endswith(".txt") else path


def _hist_quantile(h: np.ndarray, q: float) -> int:
    tot = int(h.sum())
    if tot == 0:
        return 0
    return int(np.searchsorted(np.cumsum(h), q * tot, side="left"))


def _summary(cfg: CallConfig, bam_path: str, counts: dict, targets: list, rstat: np.ndarray, dups: int,
             chist: np.ndarray, totals: dict, conv_an: str, conv_est: str, gene_acc: dict, inter: list,
             m_rates: list, m_cov: list, n_m: int, n_mv: int, n_fdr: int | None,
             nchist: np.ndarray | None = None, local: tuple[int, int] = (0, 0)) -> Report:
    """Summary of a meRanCall run (printed and written to ``<result>_stats.tsv``)."""
    aza = cfg.aza
    to = "G" if aza else "T"
    r = Report(f"meRanCall summary ({'Aza-IP' if aza else 'RNA-BSseq m5C'} mode)")
    r.section("Input")
    r.add("BAM file", bam_path)
    r.add("read orientation", cfg.read_dir)
    r.add("alignment records in BAM (called sequences)", int(sum(counts.get(t, 0) for t in targets)))
    nreads = int(rstat[0])
    r.add("alignments evaluated", nreads)
    if cfg.c_count == "ref":
        r.add(f"skipped: more than {cfg.c_cutoff} unconverted reference Cs (C cutoff)", int(rstat[1]), nreads, 1)
    elif cfg.kmax is None:
        r.add(f"skipped: more than {cfg.c_cutoff} unconverted Cs (C cutoff)", int(rstat[1]), nreads, 1)
    if cfg.kmax is not None:
        r.add(f"skipped: too many unconverted reference Cs (binomial test, alpha {cfg.read_nonconv_alpha:g}, "
              f"rate {cfg.nonconv_p0:.4f})", int(rstat[9]), nreads, 1)
    if cfg.c_cluster_n:
        r.add(f"skipped: >= {cfg.c_cluster_n} unconverted Cs within {cfg.c_cluster_w} bases", int(rstat[10]),
              nreads, 1)
    if cfg.max_dup > 0:
        r.add(f"duplicates (> {cfg.max_dup} reads with the same start, flag and CIGAR)", dups, nreads, 1)
    if rstat[2]:
        r.add("wrong mate orientation", int(rstat[2]), nreads, 1)
    r.section("Aligned bases in called regions (% of examined)")
    nb = int(rstat[3:9].sum())
    r.add("examined", nb)
    r.add(f"base quality < {cfg.min_base_q}", int(rstat[3]), nb, 1)
    r.add("mate overlap (counted once, from the better mate)", int(rstat[4]), nb, 1)
    if cfg.max_dup > 0:
        r.add("duplicate reads", int(rstat[5]), nb, 1)
    if rstat[6]:
        r.add("read ends skipped (--fskip/--rskip)", int(rstat[6]), nb, 1)
    r.add("reads above the C cutoff" if (cfg.kmax is None and not cfg.c_cluster_n)
          else "reads failing the conversion filters", int(rstat[8]), nb, 1)
    r.add("counted", int(rstat[7]), nb, 1)
    r.section("Reference Cs (strand specific)")
    ncov = int(chist[1:].sum())
    r.add("covered (>= 1 read)", ncov)
    r.add(f"covered by >= {cfg.min_cov} reads", int(chist[min(cfg.min_cov, COV_HIST):].sum()), ncov, 1)
    r.add(f"analyzed (>= {cfg.min_cov} reads, >= {cfg.min_c} Cs, SNR > {cfg.snr})", totals["refCanalyzed"])
    r.add("median coverage of covered Cs", _hist_quantile(chist[1:], 0.5) + 1)
    r.section(f"Conversion (C->{to})")
    r.add("conversion rate, all covered Cs", float(conv_est))
    r.add("conversion rate, analyzed Cs", float(conv_an))
    if cfg.conversion_rate > 0 and not cfg.calc_conv_rate:
        r.add("conversion rate used for the tests (--conversion-rate)", float(cfg.conversion_rate))
    if cfg.gene_conv_rate:
        rates = np.array([1 - c / ct for c, ct in gene_acc.values() if ct >= 100])
        r.add("genes with >= 100 C+T observations", int(rates.size))
        if rates.size:
            r.add("gene conversion rate, median", float(np.median(rates)), indent=1)
            r.add("gene conversion rate, 5th percentile", float(np.percentile(rates, 5)), indent=1)
            r.add("gene conversion rate, 95th percentile", float(np.percentile(rates, 95)), indent=1)
        if inter[1]:
            r.add("intergenic conversion rate", 1 - inter[0] / inter[1])
    if cfg.local_bg > 0:
        r.add(f"sites tested with the local background (window +-{cfg.local_bg} bases)", local[1])
        r.add("sites where the local non-conversion exceeded the gene / global one", local[0], local[1] or None, 1)
    if not cfg.calc_conv_rate:
        r.section("Calls")
        r.add("candidate sites", n_m + n_mv)
        r.add("M: reference C, methylated" if not aza else "M: reference C, C->G converted", n_m, n_m + n_mv, 1)
        r.add("MV: other reference base, likely variant", n_mv, n_m + n_mv, 1)
        if n_fdr is not None:
            r.add(f"significant at FDR {perl_num(cfg.fdr)}", n_fdr, n_m + n_mv)
        if m_rates:
            mr = np.array(m_rates)
            r.add("M sites: median methylation rate", float(np.median(mr)))
            r.add("M sites: methylation rate >= 0.5", int((mr >= 0.5).sum()), mr.size)
            r.add("M sites: median coverage", int(np.median(m_cov)))
    return r


def run_call(cfg: CallConfig, out=sys.stdout) -> dict:
    _validate(cfg)
    if cfg.conversion_rate is None or cfg.conversion_rate == 0:
        cfg.conversion_rate = -1.0
    if cfg.calc_conv_rate:
        cfg.conversion_rate = 1.0
        cfg.error_interval = 0.0
        cfg.fdr = None
        cfg.min_meth_rate = 0.0
        if not cfg.control_seq_ids:
            raise CallError("sequenceID(s) of the control sequence(s) not specified, use --control-seq-id")
    elif cfg.conversion_rate == -1 and cfg.fdr:
        log.warning("No conversion rate: p-value for methylation state will be calculated only based on "
                    "the expected sequencing error")

    bam_path = _prepare_bam(cfg.bam)
    cfg.bam = bam_path
    _resolve_read_length(cfg, out)
    _resolve_read_dir(cfg, out)
    if cfg.read_nonconv_alpha:
        if cfg.nonconv_p0 is None:
            cfg.nonconv_p0 = estimate_nonconv(cfg)
        cfg.kmax = nonconv_kmax(cfg.nonconv_p0, cfg.read_nonconv_alpha)
        print(f"Per read non-conversion rate: {cfg.nonconv_p0:.4f}; reads with >= k unconverted reference "
              f"Cs (k = {cfg.kmax[10]} of 10, {cfg.kmax[30]} of 30, {cfg.kmax[100]} of 100 Cs) are dropped "
              f"(alpha {cfg.read_nonconv_alpha:g})", file=out)
    with pysam.AlignmentFile(bam_path, "rb") as bam, pysam.FastaFile(cfg.fasta) as fa:
        targets = list(bam.references)
        if not targets:
            raise CallError(f"No valid alignments found in the supplied BAM/SAM file: {bam_path}")
        lengths = dict(zip(bam.references, bam.lengths, strict=True))
        falen = dict(zip(fa.references, fa.lengths, strict=True))
    if cfg.calc_conv_rate:
        tset = set(targets)
        missing = [c for c in cfg.control_seq_ids if c not in tset]
        for c in missing:
            log.warning("No valid alignment for %s found in %s", c, bam_path)
        targets = [c for c in cfg.control_seq_ids if c in tset]
        if not targets:
            raise CallError("No valid alignment for the supplied control sequence IDs found")
    for t in targets:
        if falen.get(t) != lengths[t]:
            raise CallError(f"the provided fasta file and SAM/BAM seem not to match:\n\n\t{cfg.fasta} <> "
                            f"{bam_path}\n\nPlease provide the fasta file that was used for mapping the reads.")
    excl = set(cfg.exclude_seq_ids)
    targets = [t for t in targets if t not in excl]
    # sequences without any mapped read (e.g. most transcripts of a transcriptome) are skipped
    counts = mapped_counts(bam_path)
    targets = [t for t in targets if counts.get(t, 0) > 0]

    if cfg.regions_bed:
        bed = read_bed_regions(cfg.regions_bed, cfg.chr_prefix)
        tset = set(targets)
        regions = [(c, max(0, s), min(e, lengths[c])) for c in targets if c in bed for s, e in bed[c]]
        missing = [c for c in bed if c not in tset]
        if missing:
            log.debug("BED sequences not in BAM: %s", missing)
    else:
        regions = [(t, 0, lengths[t]) for t in targets]

    genes = read_gtf_genes(cfg.gtf) if (cfg.gene_conv_rate and cfg.gtf) else None
    if cfg.counts_only:
        from .counts import run_counts

        return run_counts(cfg, targets, lengths, genes, out)

    if cfg.tref and (cfg.bed63 or cfg.narrow_peak):
        log.warning("not creating BED files since reads were mapped to transcripts")

    paths = _out_paths(cfg)
    for k, p in paths.items():
        if p and not (cfg.calc_conv_rate and k == "res"):
            ensure_dir(os.path.dirname(p) or ".")

    chunks = list(iter_chunks(regions, cfg.region_size))
    print(f"Working on: {bam_path}", file=out)
    if cfg.regions_bed:
        print(f"Region BED file specified: calling m5Cs on regions in file: {cfg.regions_bed} ...", file=out)
    else:
        print(f"No region BED file specified: calling m5Cs on entire alignment file: {bam_path} ...", file=out)
    print(f"Starting to process: {len(regions)} targets ({len(chunks)} regions) on {cfg.procs} CPUs ...\n",
          file=out)

    totals = dict.fromkeys(("refC", "methCT", "methCG", "methC", "refCanalyzed", "methCTanalyzed",
                            "methCanalyzed"), 0)
    dups = 0
    wrong_dir = 0
    rstat = np.zeros(11, np.int64)
    nchist = np.zeros((NC_HIST + 1, NC_HIST + 1), np.int64)
    chist = np.zeros(COV_HIST + 1, np.int64)
    all_cands: list[dict] = []
    gene_acc: dict[int | str, list[int]] = {}
    inter = [0, 0]

    def consume(r: dict) -> None:
        nonlocal dups, wrong_dir
        for k, v in r["stats"].items():
            totals[k] += v
        dups += r["dups"]
        wrong_dir += r["wrong_dir"]
        rstat[:] += r["rstat"]
        chist[:] += r["chist"]
        nchist[:] += r["nchist"]
        if r["cands"] is not None:
            r["cands"]["contig"] = r["contig"]
            all_cands.append(r["cands"])
        if r["gene_cr"] is not None:
            gc, it = r["gene_cr"]
            for g, (c_, ct_) in gc.items():
                a = gene_acc.setdefault(g, [0, 0])
                a[0] += c_
                a[1] += ct_
            inter[0] += it[0]
            inter[1] += it[1]

    if cfg.procs <= 1 or len(chunks) <= 1:
        _init_worker(cfg, genes)
        for ch in chunks:
            consume(process_chunk(ch))
        _W.clear()
    else:
        for r in ordered_map(process_chunk, chunks, cfg.procs, _init_worker, (cfg, genes)):
            consume(r)
    if wrong_dir:
        log.warning("%d read bases skipped: mate mapped in wrong direction", wrong_dir)

    # ---------------------------------------------------------------- statistics
    gene_rate: dict[int | str, float] = {}
    inter_rate = 0.0
    if cfg.gene_conv_rate:
        for g, (c_, ct_) in gene_acc.items():
            if ct_ > 0:
                gene_rate[g] = c_ / ct_
        inter_rate = inter[0] / inter[1] if inter[1] > 0 else 0.0

    lines: list[str] = []
    bed_lines: list[str] = []
    np_lines: list[str] = []
    fdr_data: list[tuple[float, str, tuple]] = []
    m5c_nr = 0
    m_rates: list[float] = []
    m_cov: list[int] = []
    tot_meth_ref = 0
    tot_mut_meth = 0
    n_local_higher = n_local_sites = 0
    base_err = 10 ** (-cfg.min_base_q / 10)

    for cd in all_cands:
        contig = cd["contig"]
        n = len(cd["pos"])
        cr = np.full(n, cfg.conversion_rate, dtype=np.float64)
        ns = cd["need_stats"]
        # observed background counts (unconverted Cs, all observations) behind a per-site background,
        # for --fisher; -1: none (the global --conversion-rate, tested against expected counts)
        bg_c = np.full(n, -1, dtype=np.int64)
        bg_ct = np.full(n, -1, dtype=np.int64)
        if cfg.gene_conv_rate:
            # cgene is an int gene id (--gtf, -1: intergenic) or a gene name (--zg, "-": no gene)
            for i in np.flatnonzero(ns):
                g = cd["cgene"][i]
                g = g if isinstance(g, str) else int(g)
                cr[i] = 1 - gene_rate.get(g, inter_rate)
                c_, ct_ = gene_acc[g] if g in gene_rate else inter
                # the site's own counts are part of its gene's sums: test against the rest
                bg_c[i] = max(c_ - int(cd["site_c"][i]), 0)
                bg_ct[i] = max(ct_ - int(cd["site_ct"][i]), 0)
        lnc = np.asarray(cd["local_nc"], dtype=np.float64)
        if cfg.local_bg > 0:
            # the larger of the gene (or global) and the local non-conversion rate is the background
            use = ns & (cr != -1) & ~np.isnan(lnc) & (1 - lnc < cr)
            n_local_higher += int(use.sum())
            n_local_sites += int((ns & ~np.isnan(lnc)).sum())
            cr[use] = 1 - lnc[use]
            bg_c[use] = cd["local_c"][use]
            bg_ct[use] = cd["local_ct"][use]
        lci = np.full(n, np.nan)
        uci = np.full(n, np.nan)
        pv = np.full(n, np.nan)
        rpv = np.full(n, np.nan)
        score = np.full(n, np.nan)
        if ns.any() and not cfg.calc_conv_rate:
            mr = cd["meth_rate"][ns]
            cv = cd["coverage"][ns]
            mn = cd["meth_nr"][ns]
            crs = cr[ns]
            bgc, bgct = bg_c[ns], bg_ct[ns]
            lo, hi = st.wilson_ci95(mr, cv)
            p_ = np.full(mr.shape[0], np.nan)
            rp_ = np.full(mr.shape[0], np.nan)
            sc_ = np.full(mr.shape[0], np.nan)
            nocr = crs == -1
            if nocr.any():
                exp_meth = np.floor(cv[nocr] * base_err * 0.25).astype(np.int64)
                p_[nocr] = st.fisher_two_sided(mn[nocr], cv[nocr] - mn[nocr], exp_meth, cv[nocr] - exp_meth)
                sc_[nocr] = mn[nocr] * lo[nocr] * 10
            w = ~nocr
            if w.any():
                mfc = st.max_false_cs(mr[w], cv[w], mn[w], cfg.error_interval)
                rp_[w] = np.maximum(st.binom_sf(mfc, mn[w], 1 - crs[w]), 0.0)
                if cfg.fisher:
                    # a per-site background (gene, local) is tested against its observed counts; the
                    # global conversion rate against the expected counts floor(cov * (1 - CR)) (1.x),
                    # which would round small per-site backgrounds away
                    obs = w & (bgct > 0)
                    exp = w & ~obs
                    if exp.any():
                        exp_meth = np.floor(cv[exp] * (1 - crs[exp])).astype(np.int64)
                        p_[exp] = st.fisher_two_sided(mn[exp], cv[exp] - mn[exp], exp_meth, cv[exp] - exp_meth)
                    if obs.any():
                        p_[obs] = st.fisher_two_sided(mn[obs], cv[obs] - mn[obs], bgc[obs], bgct[obs] - bgc[obs])
                elif cfg.legacy_binom:
                    p_[w] = st.binom_sf(mn[w], cv[w], 1 - crs[w])
                else:
                    p_[w] = st.binom_upper(mn[w], cv[w], 1 - crs[w])
                sc_[w] = mn[w] * lo[w] * -np.log10(np.maximum(p_[w], 1e-20))
            lci[ns], uci[ns], pv[ns], rpv[ns], score[ns] = lo, hi, p_, rp_, sc_

        for i in range(n):
            m5c_nr += 1
            name = f"m5C_{m5c_nr}"
            s = "+" if cd["strand"][i] == 0 else "-"
            state = STATE_NAMES[cd["state"][i]]
            mrate = f3(cd["meth_rate"][i])
            pos = int(cd["pos"][i])
            fields = (
                contig, str(pos), s, cd["refbase"][i], str(int(cd["cov"][i])), str(int(cd["meth_nr"][i])),
                mrate, str(int(cd["mut_nr"][i])), f3(cd["mut_rate"][i]), e3(cr[i]), e3(cd["snr"][i]),
                cd["mcb"][i], str(int(cd["mcbc"][i])), state, f3(lci[i]), f3(uci[i]), e6(pv[i]), e6(rpv[i]),
                f5(score[i]), cd["context"][i], cd["gene"][i], name,
            )
            if cfg.local_bg > 0:
                fields += (e3(lnc[i]),)
            lines.append("\t".join(fields))
            if state == "M":
                tot_meth_ref += 1
                m_rates.append(float(cd["meth_rate"][i]))
                m_cov.append(int(cd["coverage"][i]))
            elif state == "MV":
                tot_mut_meth += 1
            fp = rpv[i] if cfg.fdr_rate else pv[i]
            if cfg.fdr and not math.isnan(fp):
                fdr_data.append((fp, lines[-1], (contig, pos, name, s, mrate, pv[i], score[i])))
            if cfg.gref:
                sc_int = 0 if math.isnan(score[i]) else min(1000, int(10 * score[i]))
                if cfg.bed63:
                    bed_lines.append(_bed63(contig, pos, name, sc_int, s, mrate, pv[i]))
                if cfg.narrow_peak:
                    np_lines.append(_narrowpeak(contig, pos, name, sc_int, s, mrate, pv[i], float("nan")))

    if not cfg.calc_conv_rate:
        with open(paths["res"], "w") as fh:
            fh.write("#" + "\t".join(header(cfg)) + "\n")
            for ln in lines:
                fh.write(ln + "\n")
        if cfg.gref and cfg.bed63:
            _write_lines(paths["bed"], bed_lines)
        if cfg.gref and cfg.narrow_peak:
            _write_lines(paths["np"], np_lines)

    n_fdr = None
    sig_rates: list[float] = []
    if cfg.fdr:
        n_fdr, sig_rates = _write_fdr(cfg, paths, fdr_data)

    # ---------------------------------------------------------------- summary
    def rate(num: int, den: int) -> str:
        return f"{1 - num / den:.4f}" if den > 0 else "0"

    # meRanCall.pl divided by the converted Cs only (1 - C/T); fixed to 1 - C/(C+T)
    conv_an = rate(totals["methCanalyzed"], totals["methCTanalyzed"] + totals["methCanalyzed"])
    conv_est = rate(totals["methC"], totals["methCG"] if cfg.aza else totals["methCT"])
    rep = _summary(cfg, bam_path, counts, targets, rstat, dups, chist, totals, conv_an, conv_est, gene_acc,
                   inter, m_rates, m_cov, tot_meth_ref, tot_mut_meth, n_fdr, nchist,
                   (n_local_higher, n_local_sites))
    print("\nDone...", file=out)
    print(rep.text(), file=out)
    stats_tsv = hist_tsv = plot = None
    gene_cr_tsv = None
    if paths.get("res"):
        root = _strip_txt(paths["res"])
        if cfg.gene_conv_rate and (genes is not None or cfg.have_zg):
            gene_cr_tsv = _write_gene_cr(root + "_gene_cr.tsv", genes, gene_acc, inter)
        stats_tsv = rep.write_tsv(root + "_stats.tsv")
        print(f"Summary table: {stats_tsv}", file=out)
        gene_rates = np.array([1 - c / ct for c, ct in gene_acc.values() if ct >= 100]) if cfg.gene_conv_rate \
            else None
        hist_tsv, plot = _plots(cfg, root, rep.title, rstat, chist, gene_rates, np.array(m_rates),
                                np.array(sig_rates), nchist)
        if plot:
            print(f"Summary plots: {plot}", file=out)
    if not cfg.calc_conv_rate:
        print(f"Result file: {paths['res']}", file=out)
    if cfg.fdr:
        print(f"Result file at FDR {perl_num(cfg.fdr)}: {paths['fdr']}", file=out)
    if cfg.gref and cfg.bed63:
        print(f"Results in BED6+3: {paths['bed']}", file=out)
        if cfg.fdr:
            print(f"Results at FDR {perl_num(cfg.fdr)} in BED6+3: {paths['fdr_bed']}", file=out)
    if cfg.gref and cfg.narrow_peak:
        print(f"Results in narrowPeak BED: {paths['np']}", file=out)
        if cfg.fdr:
            print(f"Results at FDR {perl_num(cfg.fdr)} in narrowPeak BED: {paths['fdr_np']}", file=out)
    print("", file=out)
    return {"totals": totals, "dups": dups, "calls": len(lines), "fdr_calls": n_fdr,
            "methylated": tot_meth_ref, "mut_methylated": tot_mut_meth,
            "conv_rate_analyzed": conv_an, "conv_rate_estimated": conv_est, "paths": paths,
            "stats_tsv": stats_tsv, "hist_tsv": hist_tsv, "gene_cr_tsv": gene_cr_tsv, "stats_plot": plot,
            "summary": rep.rows}


RATE_BINS = np.linspace(0, 1, 21)  # methylation rate histogram (0.05 wide bins)


def _cr_bins(rates: np.ndarray) -> np.ndarray:
    """0.001 wide bins from (about) the 1st percentile of the gene conversion rates to 1."""
    lo = max(0.0, math.floor(float(np.percentile(rates, 1)) * 100) / 100) if rates.size else 0.9
    return np.linspace(lo, 1.0, int(round((1.0 - lo) * 1000)) + 1)


def _plots(cfg: CallConfig, root: str, heading: str, rstat: np.ndarray, chist: np.ndarray,
           gene_rates: np.ndarray | None, m_rates: np.ndarray, sig_rates: np.ndarray,
           nchist: np.ndarray | None = None) -> tuple[str, str | None]:
    """``<root>_hist.tsv`` and ``<root>_stats.png``: fate of the examined bases, coverage of the
    reference Cs, gene conversion rates, methylation rates of the M sites."""
    to = "G" if cfg.aza else "T"
    base_parts = [("counted", int(rstat[7]), P.SERIES[0]),
                  ("mate overlap (counted once)", int(rstat[4]), P.SERIES[1]),
                  (f"base quality < {cfg.min_base_q}", int(rstat[3]), P.SERIES[2]),
                  ("duplicate reads", int(rstat[5]), P.SERIES[3]),
                  ("reads above the C cutoff" if (cfg.kmax is None and not cfg.c_cluster_n)
                   else "reads failing the conversion filters", int(rstat[8]), P.SERIES[4]),
                  ("read ends skipped", int(rstat[6]), P.SERIES[5])]
    base_parts = [p for p in base_parts if p[1] or p[0] == "counted"]
    nz = np.flatnonzero(chist[1:])
    last = int(nz[-1]) + 2 if nz.size else 1
    cov = chist[1:last]  # coverage 1 .. last-1 (last bin: >= COV_HIST)
    ncov = int(cov.sum())
    ge = np.cumsum(cov[::-1])[::-1] if ncov else cov  # Cs with coverage >= x
    hists: dict[str, list] = {
        "bases": [(k, v) for k, v, _ in base_parts],
        "c_coverage": [(i + 1, int(v)) for i, v in enumerate(cov) if v],
    }
    cr_edges = None
    if gene_rates is not None and gene_rates.size:
        cr_edges = _cr_bins(gene_rates)
        h, _ = np.histogram(np.clip(gene_rates, cr_edges[0], 1.0), cr_edges)
        hists["gene_conversion_rate"] = [(f"{x:.3f}", int(v)) for x, v in zip(cr_edges[:-1], h, strict=True)]
    hm, _ = np.histogram(m_rates, RATE_BINS)
    hists["m_sites_meth_rate"] = [(f"{x:.2f}", int(v)) for x, v in zip(RATE_BINS[:-1], hm, strict=True)]
    if cfg.fdr:
        hs, _ = np.histogram(sig_rates, RATE_BINS)
        hists["m_sites_meth_rate_fdr"] = [(f"{x:.2f}", int(v)) for x, v in zip(RATE_BINS[:-1], hs, strict=True)]
    if nchist is not None and nchist.any():
        # per read: unconverted Cs of the covered reference Cs (reads starting in the regions)
        uc = nchist.sum(axis=0)
        hists["read_unconverted"] = [(i if i < NC_HIST else f">={NC_HIST}", int(v)) for i, v in enumerate(uc) if v]
        nz = np.arange(NC_HIST + 1)
        frac = [(f"{x:.2f}", 0) for x in np.linspace(0, 1, 21)]
        h = np.zeros(21, np.int64)
        for n_c in range(1, NC_HIST + 1):  # reads without reference C are not informative
            row = nchist[n_c]
            if row.any():
                h += np.bincount(np.minimum((nz[:n_c + 1] / n_c * 20).round().astype(int), 20),
                                 weights=row[:n_c + 1], minlength=21).astype(np.int64)
        hists["read_unconverted_fraction"] = [(x, int(v)) for (x, _), v in zip(frac, h, strict=True)]
    hist_tsv = P.write_hist(root + "_hist.tsv", hists)
    if cfg.no_plots:
        return hist_tsv, None
    plt = P.pyplot()
    if plt is None:
        return hist_tsv, None
    fig, ax = P.figure(plt, [["bases"] * 3, ["cov", "cr", "mr"]], heading, (13, 5.6), [1, 1.9])
    P.stacked_share(ax["bases"], base_parts, "Aligned bases in called regions", "bases examined")
    a = ax["cov"]
    if ncov:
        x = np.arange(1, cov.size + 1)
        a.step(x, 100.0 * ge / ncov, where="post", color=P.SERIES[0], lw=2)
        a.set_xscale("log")
        a.xaxis.set_major_formatter(lambda v, _: f"{v:g}")
        a.set_ylim(0, 102)
        a.yaxis.set_major_formatter(lambda y, _: f"{y:.0f}%")
        a.axvline(cfg.min_cov, color=P.INK2, lw=1, ls=":")
        at = int(min(cfg.min_cov, cov.size)) - 1
        a.annotate(f"{100.0 * ge[at] / ncov:.1f}% >= {cfg.min_cov} reads", (cfg.min_cov, 100.0 * ge[at] / ncov),
                   xytext=(6, 8), textcoords="offset points", fontsize=7.5, color=P.INK)
        a.set_xlabel("coverage (reads)", fontsize=8, color=P.INK2)
        a.set_ylabel("Cs with at least this coverage", fontsize=8, color=P.INK2)
        P.title(a, "Coverage of reference Cs", f"{P.fmt_n(ncov)} covered Cs (strand specific)")
    else:
        P.empty(a, "no covered reference C")
    a = ax["cr"]
    if cr_edges is not None:
        h, _ = np.histogram(np.clip(gene_rates, cr_edges[0], 1.0), cr_edges)
        a.bar(cr_edges[:-1], h, width=np.diff(cr_edges), align="edge", color=P.SERIES[0])
        med = float(np.median(gene_rates))
        a.axvline(med, color=P.INK, lw=1, ls="--")
        a.annotate(f"median {med:.4f}", (med, a.get_ylim()[1] * 0.92), xytext=(-6, 0), textcoords="offset points",
                   ha="right", fontsize=7.5, color=P.INK)
        a.set_xlabel(f"C->{to} conversion rate per gene", fontsize=8, color=P.INK2)
        a.set_ylabel("genes", fontsize=8, color=P.INK2)
        a.grid(axis="x", visible=False)
        P.title(a, "Gene conversion rates", f"{gene_rates.size:,} genes with >= 100 C+{to} observations"
                f"{'' if cr_edges[0] == 0 else f'; values < {cr_edges[0]:.2f} in the first bin'}")
    else:
        P.empty(a, "gene conversion rates not estimated (--gene-conv-rate)")
    a = ax["mr"]
    if cfg.calc_conv_rate:
        P.empty(a, "no calls (--calc-conv-rate)")
    elif m_rates.size:
        w = RATE_BINS[1] - RATE_BINS[0]
        if cfg.fdr:
            a.bar(RATE_BINS[:-1] + w * 0.05, hm, width=w * 0.45, align="edge", color=P.SERIES[0],
                  label=f"all M sites ({m_rates.size:,})")
            a.bar(RATE_BINS[:-1] + w * 0.5, hs, width=w * 0.45, align="edge", color=P.SERIES[1],
                  label=f"FDR {perl_num(cfg.fdr)} ({sig_rates.size:,})")
            a.legend(fontsize=7.5, frameon=False, labelcolor=P.INK)
        else:
            a.bar(RATE_BINS[:-1], hm, width=w * 0.9, align="edge", color=P.SERIES[0])
        a.set_xlim(0, 1)
        a.grid(axis="x", visible=False)
        a.set_xlabel("methylation rate", fontsize=8, color=P.INK2)
        a.set_ylabel("sites", fontsize=8, color=P.INK2)
        P.title(a, "Methylation rate of M sites", f"reference C sites passing the filters; "
                f"median {float(np.median(m_rates)):.3f}")
    else:
        P.empty(a, "no M sites called")
    return hist_tsv, P.save(fig, root + "_stats.png")


def _write_gene_cr(path: str, genes: GeneTable | None, gene_acc: dict, inter: list) -> str:
    """Conversion rate per gene: gene, unconverted (C), C + converted (T), rate; the intergenic Cs last.
    ``gene_acc`` is keyed by GTF gene id (``genes`` given) or directly by gene name (--zg, ``genes`` is
    None)."""
    with open(path, "w") as fh:
        fh.write("gene\tC\tC+T\tconversion_rate\n")
        for g in sorted(gene_acc):
            c_, ct_ = gene_acc[g]
            if ct_ > 0:
                name = genes.names[g] if genes is not None else g
                fh.write(f"{name}\t{c_}\t{ct_}\t{1 - c_ / ct_:.6f}\n")
        if inter[1] > 0:
            fh.write(f"{INTERGENIC}\t{inter[0]}\t{inter[1]}\t{1 - inter[0] / inter[1]:.6f}\n")
    return path


def _bed63(contig, pos, name, score, strand, mrate, pv) -> str:
    return "\t".join((contig, str(pos - 1), str(pos), name, str(score), strand,
                      perl_num(float(mrate) * 100), _neglog10(pv), "-1", "0"))


def _narrowpeak(contig, pos, name, score, strand, mrate, pv, qv) -> str:
    # narrowPeak (ENCODE): signalValue, pValue (-log10), qValue (-log10), peak
    return "\t".join((contig, str(pos - 1), str(pos), name, str(score), strand, mrate,
                      _neglog10(pv), _neglog10(qv), "0"))


def _write_lines(path: str, lines: list[str]) -> None:
    with open(path, "w") as fh:
        for ln in lines:
            fh.write(ln + "\n")


def _write_fdr(cfg: CallConfig, paths: dict[str, str], data: list) -> tuple[int, list[float]]:
    pvals = np.array([d[0] for d in data], dtype=np.float64)
    order, adj = st.bh_adjust(pvals)
    sig = adj <= cfg.fdr
    adj_name = "p-value_mRate_adj" if cfg.fdr_rate else "p-value_mState_adj"
    hdr = header(cfg)[:18] + [adj_name] + header(cfg)[18:]
    fdr_txt = f"No significant m5Cs found at FDR: {perl_num(cfg.fdr)}\n"
    nsig = int(sig.sum())
    bed_l: list[str] = []
    np_l: list[str] = []
    m_rates: list[float] = []  # methylation rates of the significant M sites
    with open(paths["fdr"], "w") as fh:
        fh.write("#" + "\t".join(hdr) + "\n")
        if nsig == 0:
            fh.write(fdr_txt)
        for rank in range(nsig):
            i = order[rank]
            _, line, (contig, pos, name, s, mrate, pv, score) = data[i]
            f = line.split("\t")
            if f[13] == "M":
                m_rates.append(float(f[6]))
            f.insert(18, e6(adj[rank]))
            fh.write("\t".join(f) + "\n")
            sc_int = 0 if math.isnan(score) else min(1000, int(10 * score))
            bed_l.append(_bed63(contig, pos, name, sc_int, s, mrate, adj[rank]))
            np_l.append(_narrowpeak(contig, pos, name, sc_int, s, mrate, pv, adj[rank]))
    if cfg.gref and cfg.bed63:
        _write_lines(paths["fdr_bed"], bed_l or [fdr_txt.rstrip()])
    if cfg.gref and cfg.narrow_peak:
        _write_lines(paths["fdr_np"], np_l or [fdr_txt.rstrip()])
    return nsig, m_rates

