"""Counts at a given list of sites (``merantk call --sites FILE --counts-only``).

For the joint analysis of replicates every sample is counted at the *union* of the sites called in
any sample, so that a site missed in one sample by a threshold is a count (often a small one), not a
missing value. The same read and base filters as in the calling are applied; the output holds, per
site, the counts and the conversion rate (background) the call would use: the gene (or global) rate
and, with ``--local-bg``, the local non-conversion rate.
"""

from __future__ import annotations

import logging
import os
import sys

import numpy as np

from ..core.fmt import e3
from ..core.io import ensure_dir, open_text
from ..core.procpool import ordered_map
from . import caller as K
from .pileup import C, G, T, count_region, encode, gather_reads

log = logging.getLogger("merantk.call")

COUNTS_HEADER = ["SeqID", "refPos", "refStrand", "refBase", "cov", "C_count", "conv_count", "coverage", "CR",
                 "localNC", "geneName"]


def read_sites(path: str, chr_prefix: str = "") -> dict[str, dict[int, set[int]]]:
    """Sites file: tab separated ``SeqID, refPos (1-based), refStrand (+/-)`` (a meRanCall result table
    qualifies); returns contig -> strand (0/1) -> positions (1-based)."""
    sites: dict[str, dict[int, set[int]]] = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("No significant") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[2] not in ("+", "-"):
                raise K.CallError(f"{path}: expected tab separated SeqID, position and strand (+/-), got: {line!r}")
            d = sites.setdefault(chr_prefix + f[0], {0: set(), 1: set()})
            d[0 if f[2] == "+" else 1].add(int(f[1]))
    return sites


def read_gene_cr(path: str) -> tuple[dict[str, float], float | None]:
    """Gene conversion rates written by meRanCall (``<result>_gene_cr.tsv``): gene -> rate, and the
    intergenic rate."""
    rates: dict[str, float] = {}
    inter = None
    with open(path) as fh:
        next(fh)
        for line in fh:
            g, _c, _ct, rate = line.rstrip("\n").split("\t")[:4]
            if g == K.INTERGENIC:
                inter = float(rate)
            else:
                rates[g] = float(rate)
    return rates, inter


def _count_sites_chunk(arg: tuple[str, int, int, dict[int, list[int]]]) -> dict:
    contig, cs, ce, want = arg
    cfg: K.CallConfig = K._W["cfg"]
    genes = K._W["genes"]
    bam = K._W["bam"]
    fa = K._W["fa"]
    params = K._W["params"]
    clen = fa.get_reference_length(contig)
    ref_codes = encode(fa.fetch(contig, cs, ce).upper())
    want_gene = genes is None and cfg.have_zg  # ZG tag (meRanT): only needed without a GTF gene lookup
    gene_names: dict[str, int] = {}
    batch = gather_reads(bam, contig, cs, ce, track_dups=cfg.max_dup > 0, max_dup=cfg.max_dup,
                         want_gene=want_gene, gene_names=gene_names)
    cnt = gene_last = None
    if batch.n:
        ref_ext, ext_start = None, 0
        if params.per_read_ref:
            ext_start = max(0, min(cs, int(batch.start.min())))
            ref_ext = encode(fa.fetch(contig, ext_start, min(clen, max(ce, batch.max_end))).upper())
        cnt, gene_last = count_region(batch, ref_codes, cs, ce, params, ref_ext, ext_start)[1:3]
    if cnt is None:
        cnt = np.zeros((ce - cs, 2, 5), np.int32)
    if gene_last is None:
        gene_last = np.full(ce - cs, -1, np.int32)
    gene_rev = {v: k for k, v in gene_names.items()}
    if cfg.local_bg > 0:
        W = cfg.local_bg
        cntL = K._flank_counts(contig, cs - W, cs, clen, bam, fa, params)
        cntR = K._flank_counts(contig, ce, ce + W, clen, bam, fa, params)
        ref_e = encode(fa.fetch(contig, cs - cntL.shape[0], ce + cntR.shape[0]).upper())
    conv = G if cfg.aza else T
    rows = []
    for s, plist in want.items():
        if not plist:
            continue
        pos = np.asarray(sorted(plist))
        idx = pos - 1 - cs
        rb = ref_codes if s == 0 else np.where(ref_codes < 4, 3 - ref_codes, 4).astype(np.uint8)
        if cfg.local_bg > 0:
            rb_ext = ref_e if s == 0 else np.where(ref_e < 4, 3 - ref_e, 4).astype(np.uint8)
            lnc = K._local_nonconv(cnt, cntL, cntR, s, rb_ext, cfg.local_bg, cfg.local_bg_min, cfg.aza)[idx]
        else:
            lnc = np.full(idx.size, np.nan)
        if genes is not None:
            gl = K.gene_lookup(genes, contig, s, pos)
            gnames = [genes.names[g] if g >= 0 else "-" for g in gl]
        elif want_gene:
            gnames = [gene_rev.get(int(gene_last[i]), "-") for i in idx]
        else:
            gnames = ["-"] * idx.size
        tot = cnt[idx, s, :].sum(axis=1)
        cC = cnt[idx, s, C].astype(np.int64)
        co = cnt[idx, s, conv].astype(np.int64)
        for k in range(idx.size):
            rows.append((int(pos[k]), s, "ACGTN"[rb[idx[k]]], int(tot[k]), int(cC[k]), int(co[k]), float(lnc[k]),
                         gnames[k]))
    return {"contig": contig, "rows": rows}


def run_counts(cfg: K.CallConfig, targets: list[str], lengths: dict[str, int], genes, out=sys.stdout) -> dict:
    if not cfg.sites:
        raise K.CallError("--counts-only needs the sites to count: --sites FILE")
    sites = read_sites(cfg.sites, cfg.chr_prefix)
    chunks = []
    tset = set(targets)
    nsites = 0
    for contig in targets:
        d = sites.get(contig)
        if not d:
            continue
        for s in (0, 1):  # positions outside of the sequence cannot be counted
            bad = {p for p in d[s] if p < 1 or p > lengths[contig]}
            if bad:
                log.warning("%s: %d sites outside of the sequence ignored", contig, len(bad))
                d[s] -= bad
        nsites += len(d[0]) + len(d[1])
        size = cfg.region_size
        by_chunk: dict[int, dict[int, list[int]]] = {}
        for s in (0, 1):
            for p in d[s]:
                by_chunk.setdefault((p - 1) // size, {0: [], 1: []})[s].append(p)
        for k in sorted(by_chunk):
            chunks.append((contig, k * size, min(lengths[contig], (k + 1) * size), by_chunk[k]))
    missing = [c for c in sites if c not in tset]
    if missing:
        log.warning("%d of the sequences with sites have no alignments in the BAM file (counts are 0): %s",
                    len(missing), ", ".join(missing[:5]))
    gene_rates, inter_rate = ({}, None)
    if cfg.gene_cr_table:
        gene_rates, inter_rate = read_gene_cr(cfg.gene_cr_table)
    print(f"Counting {nsites} sites in {len(chunks)} regions on {cfg.procs} CPUs ...", file=out)

    results: dict[str, list] = {}

    def consume(r: dict) -> None:
        results.setdefault(r["contig"], []).extend(r["rows"])

    if cfg.procs <= 1 or len(chunks) <= 1:
        K._init_worker(cfg, genes)
        for ch in chunks:
            consume(_count_sites_chunk(ch))
        K._W.clear()
    else:
        for r in ordered_map(_count_sites_chunk, chunks, cfg.procs, K._init_worker, (cfg, genes)):
            consume(r)

    ensure_dir(os.path.dirname(cfg.out or ".") or ".")
    with open(cfg.out, "w") as fh:
        fh.write("#" + "\t".join(COUNTS_HEADER) + "\n")
        # the sites file order is kept per contig by position and strand
        for contig in targets + [c for c in sites if c not in tset]:
            rows = sorted(results.get(contig, []), key=lambda r: (r[0], r[1]))
            for pos, s, rb, tot, cC, co, lnc, gene in rows:
                if cfg.conversion_rate and cfg.conversion_rate > 0:
                    cr = cfg.conversion_rate
                else:
                    cr = -1.0
                if gene_rates:
                    cr = gene_rates[gene] if gene in gene_rates else (inter_rate if inter_rate is not None else cr)
                if cr != -1.0 and cfg.local_bg > 0 and not np.isnan(lnc) and 1 - lnc < cr:
                    cr = 1 - lnc
                fh.write("\t".join((contig, str(pos), "+" if s == 0 else "-", rb, str(tot), str(cC), str(co),
                                    str(cC + co), e3(cr), e3(lnc), gene)) + "\n")
        for contig in [c for c in sites if c not in tset]:  # sequences without alignments: zeros
            for s in (0, 1):
                for pos in sorted(sites[contig][s]):
                    fh.write("\t".join((contig, str(pos), "+" if s == 0 else "-", "N", "0", "0", "0", "0",
                                        e3(cfg.conversion_rate if cfg.conversion_rate else -1.0), e3(float("nan")),
                                        "-")) + "\n")
    print(f"Counts: {cfg.out}", file=out)
    return {"counts": cfg.out, "sites": nsites}
