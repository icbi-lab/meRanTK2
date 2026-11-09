"""Read-centric pileup counting for methylation calling.

The original meRanCall ran a Bio::DB::Sam pileup and executed Perl code for every read at
every covered position. Here all reads of a region are gathered once and a numba kernel
walks their CIGARs, applying exactly the same per position/per read filters in the same
order (meRanCall.pl:analyzePileup):

 1. bases directly followed by an insertion/deletion and deletion/ref-skip positions are ignored
 2. base quality filter
 3. mate overlap: of several reads with the same name covering a position only the first one
    in pileup order counts, unless a later one has a strictly higher base quality
 4. duplicates: reads with identical start/CIGAR/flag beyond ``max_dup`` per position are dropped
 5. 5'/3' end skipping
 6. N in read or reference
 7. strand assignment
 8. total coverage counter (before the C cutoff)
 9. reads failing the per read conversion filters are ignored: more than ``c_cutoff`` C (G on the
    minus strand) in the read (default) or unconverted reference Cs (``ref_mode``), a per read
    binomial non-conversion test (``kmax``) and clusters of unconverted Cs (``clus_n``/``clus_w``)
10. base counting

Reads are processed in BAM (coordinate) order which is the order the samtools pileup engine
presented them in, so order dependent filters (3, 4) behave identically.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit

# base codes
A, C, G, T, N = 0, 1, 2, 3, 4
BASES = "ACGTN"

_CODE = np.full(256, N, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _CODE[ord(_b)] = _i
    _CODE[ord(_b.lower())] = _i

FILTER_FLAGS = 0x4 | 0x100 | 0x200 | 0x400  # unmapped, secondary, qc-fail, duplicate


def encode(seq: bytes | str) -> np.ndarray:
    if isinstance(seq, str):
        seq = seq.encode()
    return _CODE[np.frombuffer(seq, dtype=np.uint8)]


@dataclass
class ReadBatch:
    """Struct-of-arrays representation of the reads overlapping a region."""

    start: np.ndarray  # int64, 0-based leftmost reference position
    flag: np.ndarray  # int32
    cig_off: np.ndarray  # int64 (n+1)
    cig_ops: np.ndarray  # uint8
    cig_lens: np.ndarray  # int32
    seq_off: np.ndarray  # int64 (n+1)
    seq: np.ndarray  # uint8 base codes
    qual: np.ndarray  # uint8 phred
    mate_prev: np.ndarray  # int64, previous read (same name) index or -1
    has_next: np.ndarray  # bool, a later read with the same name exists
    dup_key: np.ndarray  # int64, id of tracked duplicate key or -1
    n_dup_keys: int
    gene: np.ndarray  # int32 index into gene name list or -1
    qnames: list[str] | None
    max_end: int = 0  # largest reference end (0-based, exclusive) of the reads

    @property
    def n(self) -> int:
        return int(self.start.shape[0])


def gather_reads(bam, contig: str, start: int, end: int, *, track_dups: bool, max_dup: int,
                 want_gene: bool, gene_names: dict[str, int]) -> ReadBatch:
    """Collect all reads overlapping ``[start, end)`` (0-based) that pass the default
    pileup flag mask into a :class:`ReadBatch`."""
    starts: list[int] = []
    flags: list[int] = []
    cig_ops: list[int] = []
    cig_lens: list[int] = []
    cig_off = [0]
    seqs: list[bytes] = []
    quals: list[bytes] = []
    seq_off = [0]
    mate_prev: list[int] = []
    has_next: list[bool] = []
    genes: list[int] = []
    qnames: list[str] = []
    last_by_name: dict[str, int] = {}
    dup_keys: list[tuple] = []
    dup_count: dict[tuple, int] = {}

    idx = 0
    max_end = 0
    for r in bam.fetch(contig, start, end):
        flag = r.flag
        if flag & FILTER_FLAGS:
            continue
        cig = r.cigartuples
        if not cig:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        starts.append(r.reference_start)
        re_ = r.reference_end
        if re_ is not None and re_ > max_end:
            max_end = re_
        flags.append(flag)
        for op, ln in cig:
            cig_ops.append(op)
            cig_lens.append(ln)
        cig_off.append(len(cig_ops))
        seqs.append(seq.encode())
        q = r.query_qualities
        quals.append(bytes(q) if q is not None else b"\xff" * len(seq))
        seq_off.append(seq_off[-1] + len(seq))
        name = r.query_name
        qnames.append(name)
        if flag & 0x1:
            prev = last_by_name.get(name, -1)
            if prev >= 0:
                has_next[prev] = True
            last_by_name[name] = idx
            mate_prev.append(prev)
        else:
            mate_prev.append(-1)
        has_next.append(False)
        if track_dups:
            key = (r.reference_start, flag, tuple(cig))
            dup_keys.append(key)
            dup_count[key] = dup_count.get(key, 0) + 1
        if want_gene:
            if r.has_tag("ZG"):
                g = str(r.get_tag("ZG"))
                gi = gene_names.setdefault(g, len(gene_names))
            else:
                gi = -1
            genes.append(gi)
        idx += 1

    n = idx
    dup_key = np.full(n, -1, dtype=np.int64)
    n_dup = 0
    if track_dups and n:
        ids: dict[tuple, int] = {}
        for i, key in enumerate(dup_keys):
            if dup_count[key] > max_dup:
                k = ids.get(key)
                if k is None:
                    k = ids[key] = len(ids)
                dup_key[i] = k
        n_dup = len(ids)

    return ReadBatch(
        start=np.asarray(starts, dtype=np.int64),
        flag=np.asarray(flags, dtype=np.int32),
        cig_off=np.asarray(cig_off, dtype=np.int64),
        cig_ops=np.asarray(cig_ops, dtype=np.uint8),
        cig_lens=np.asarray(cig_lens, dtype=np.int32),
        seq_off=np.asarray(seq_off, dtype=np.int64),
        seq=encode(b"".join(seqs)) if seqs else np.zeros(0, np.uint8),
        qual=np.frombuffer(b"".join(quals), dtype=np.uint8) if quals else np.zeros(0, np.uint8),
        mate_prev=np.asarray(mate_prev, dtype=np.int64),
        has_next=np.asarray(has_next, dtype=np.bool_),
        dup_key=dup_key,
        n_dup_keys=n_dup,
        gene=np.asarray(genes if want_gene else [-1] * n, dtype=np.int32),
        qnames=qnames,
        max_end=max_end,
    )


@dataclass
class CountParams:
    min_bq: int = 30
    qs_offset: int = 0  # 0 for phred+33, 31 for phred+64
    max_dup: int = 0
    c_cutoff: int = 3
    gref: bool = True
    read_dir_fr: bool = True
    fskip5: int = 0
    fskip3: int = 0
    rskip5: int = 0
    rskip3: int = 0
    read_len: int = 100  # original length of mate 1 / single-end reads
    read_len2: int = 100  # original length of mate 2
    aza: bool = False
    legacy_del: bool = False
    legacy_edge: bool = False
    # per read conversion filters on reference Cs (see count_kernel); off by default
    ref_mode: bool = False  # C cutoff on unconverted reference Cs instead of all read Cs
    kmax: np.ndarray | None = None  # kmax[n]: drop reads with >= kmax[n] unconverted of n reference Cs
    clus_n: int = 0  # drop reads with >= clus_n unconverted Cs within clus_w reference bases
    clus_w: int = 0

    @property
    def per_read_ref(self) -> bool:
        return self.ref_mode or self.kmax is not None or self.clus_n > 0


NC_HIST = 128  # per read histogram of reference Cs x unconverted Cs (last bin: >= NC_HIST)


@njit(cache=True)
def _read_conversion(j, r_start, cig_off, cig_ops, cig_lens, seq_off, seq, qual, ref_ext, ext_start,
                     strand, comp, min_bq, qs_offset, clus_n, clus_w, cpos):
    """Reference Cs covered by aligned, quality filtered bases of read ``j`` and how many of them
    are unconverted (read C on reference C, G/G on the minus strand); whether ``clus_n``
    unconverted Cs lie within ``clus_w`` reference bases."""
    target_ref = 2 if comp else 1  # reference base of a C on the analysed strand
    n_c = 0
    n_uc = 0
    clustered = False
    rp = r_start[j]
    qp = 0
    s0 = seq_off[j]
    L = ref_ext.shape[0]
    for oi in range(cig_off[j], cig_off[j + 1]):
        op = cig_ops[oi]
        ln = cig_lens[oi]
        if op == 0 or op == 7 or op == 8:
            for i in range(ln):
                k = rp + i - ext_start
                if k < 0 or k >= L:
                    continue
                if ref_ext[k] != target_ref:
                    continue
                if np.int16(qual[s0 + qp + i]) - qs_offset < min_bq:
                    continue
                n_c += 1
                if seq[s0 + qp + i] == target_ref:
                    if clus_n > 0:
                        cpos[n_uc] = rp + i
                        if n_uc + 1 >= clus_n and rp + i - cpos[n_uc + 1 - clus_n] < clus_w:
                            clustered = True
                    n_uc += 1
            rp += ln
            qp += ln
        elif op == 2 or op == 3:
            rp += ln
        elif op == 1 or op == 4:
            qp += ln
    return n_c, n_uc, clustered


@njit(cache=True)
def _aligned_len(cig_ops, cig_lens, c0, c1):
    n = 0
    for oi in range(c0, c1):
        op = cig_ops[oi]
        if op == 0 or op == 7 or op == 8 or op == 2:
            n += cig_lens[oi]
    return n


@njit(cache=True)
def _lookup(mpos, mq, off, cnt, p):
    # binary search reference position p in the stored (ascending) positions of one read
    lo = off
    hi = off + cnt
    while lo < hi:
        mid = (lo + hi) >> 1
        if mpos[mid] < p:
            lo = mid + 1
        else:
            hi = mid
    if lo < off + cnt and mpos[lo] == p:
        return mq[lo]
    return -1


@njit(cache=True)
def count_kernel(chunk_start, chunk_end, ref,
                 r_start, r_flag, cig_off, cig_ops, cig_lens, seq_off, seq, qual,
                 mate_prev, has_next, dup_key, n_dup_keys, gene,
                 min_bq, qs_offset, max_dup, c_cutoff, gref, read_dir_fr,
                 f5, f3, r5, r3, ori_len, ori_len2, count_c_as, legacy_del, legacy_edge,
                 ref_mode, ref_ext, ext_start, kmax, clus_n, clus_w):
    """Count bases per position/strand. ``count_c_as`` is the base code counted for the C cutoff
    on the plus strand (C); on the minus strand its complement is used.

    With ``ref_mode``, a non-empty ``kmax`` or ``clus_n`` > 0 the per read conversion is measured
    on the reference Cs covered by the read (``ref_ext`` from ``ext_start`` covers all reads):
    the C cutoff applies to the unconverted reference Cs, reads with >= ``kmax[n]`` unconverted of
    ``n`` reference Cs and reads with ``clus_n`` unconverted Cs within ``clus_w`` bases are dropped."""
    L = chunk_end - chunk_start
    n = r_start.shape[0]
    cov = np.zeros((L, 2), dtype=np.int32)
    cnt = np.zeros((L, 2, 5), dtype=np.int32)
    gene_last = np.full(L, -1, dtype=np.int32)
    is_dup = np.zeros(n, dtype=np.bool_)
    wrong_dir = 0
    # metrics: reads starting in the chunk, of these with > c_cutoff Cs, in wrong direction;
    # bases dropped for low quality, mate overlap, duplicates, read end skipping, counted bases,
    # bases of reads above the C cutoff
    # [9] reads failing the non-conversion test, [10] reads with clustered unconverted Cs
    rstat = np.zeros(11, dtype=np.int64)
    skip_any = (f5 + f3 + r5 + r3) != 0
    per_read_ref = ref_mode or kmax.shape[0] > 0 or clus_n > 0
    nk = kmax.shape[0]
    # reads starting in the chunk: reference Cs x unconverted Cs
    nchist = np.zeros((NC_HIST + 1, NC_HIST + 1), dtype=np.int64)
    cpos = np.zeros(4096, dtype=np.int64)

    # storage for mate overlap qualities (only reads followed by a read with the same name)
    m_off = np.zeros(n, dtype=np.int64)
    m_cnt = np.zeros(n, dtype=np.int64)
    tot = 0
    for j in range(n):
        m_off[j] = tot
        if has_next[j]:
            tot += _aligned_len(cig_ops, cig_lens, cig_off[j], cig_off[j + 1])
    mpos = np.empty(tot, dtype=np.int64)
    mq = np.empty(tot, dtype=np.int16)

    # duplicate counters: one counter per aligned base of the key
    d_off = np.full(n_dup_keys, -1, dtype=np.int64)
    dtot = 0
    for j in range(n):
        k = dup_key[j]
        if k >= 0 and d_off[k] < 0:
            d_off[k] = dtot
            dtot += _aligned_len(cig_ops, cig_lens, cig_off[j], cig_off[j + 1])
    dbuf = np.zeros(dtot, dtype=np.int32)

    for j in range(n):
        flag = r_flag[j]
        rev = (flag & 16) != 0
        paired = (flag & 1) != 0
        first = True
        if paired:
            first = (flag & 64) != 0

        # strand assignment (meRanCall.pl:895-941, rf orientation fixed)
        comp = False
        strand = 0
        wrong = False
        if gref:
            if read_dir_fr:
                if rev == first:  # reversed first mate / forward second mate
                    strand = 1
                    comp = True
            else:
                if rev != first:  # forward first mate / reversed second mate
                    strand = 1
                    comp = True
        else:
            if read_dir_fr and (rev == first):
                wrong = True

        s0 = seq_off[j]
        s1 = seq_off[j + 1]
        qlen = s1 - s0
        target = count_c_as if strand == 0 else 3 - count_c_as
        drop = False
        over = False
        failed = False
        clustered = False
        n_c = 0
        n_uc = 0
        if per_read_ref:
            if qlen > cpos.shape[0]:
                cpos = np.zeros(qlen, dtype=np.int64)
            n_c, n_uc, clustered = _read_conversion(j, r_start, cig_off, cig_ops, cig_lens, seq_off, seq, qual,
                                                    ref_ext, ext_start, strand, comp, min_bq, qs_offset,
                                                    clus_n, clus_w, cpos)
            failed = nk > 0 and n_uc >= kmax[n_c if n_c < nk else nk - 1]
        if ref_mode:
            over = n_uc > c_cutoff
        elif nk == 0:  # the binomial test replaces the fixed cutoff
            ccount = 0
            for i in range(s0, s1):
                if seq[i] == target:
                    ccount += 1
            over = ccount > c_cutoff
        drop = over or failed or clustered
        if r_start[j] >= chunk_start:
            rstat[0] += 1
            if over:
                rstat[1] += 1
            if wrong:
                rstat[2] += 1
            if per_read_ref:
                if failed:
                    rstat[9] += 1
                if clustered:
                    rstat[10] += 1
                if not wrong:
                    nchist[min(n_c, NC_HIST), min(n_uc, NC_HIST)] += 1

        lo = 0
        hi = qlen
        if skip_any:
            if (not paired) or first:
                s5 = f5
                s3 = f3
                trimmed = ori_len - qlen
            else:
                s5 = r5
                s3 = r3
                trimmed = ori_len2 - qlen
            s3c = s3 - trimmed
            if s3c < 0:
                s3c = 0
            if rev:
                lo = s3c
                hi = qlen - s5
            else:
                lo = s5
                hi = qlen - s3c
            if legacy_edge:  # meRanTK <= 1.3 kept one base too many at the trimmed end
                hi += 1

        prev = mate_prev[j]
        dk = dup_key[j]
        dbase = d_off[dk] if dk >= 0 else 0
        rp = r_start[j]
        qp = 0
        aidx = 0
        c0 = cig_off[j]
        c1 = cig_off[j + 1]
        done = False
        for oi in range(c0, c1):
            if done:
                break
            op = cig_ops[oi]
            ln = cig_lens[oi]
            is_m = op == 0 or op == 7 or op == 8
            is_d = op == 2
            if is_m or (is_d and legacy_del):
                next_indel = is_m and (oi + 1 < c1) and (cig_ops[oi + 1] == 1 or cig_ops[oi + 1] == 2)
                for i in range(ln):
                    p = rp + i
                    if p >= chunk_end:
                        done = True
                        break
                    if p < chunk_start:
                        continue
                    if next_indel and i == ln - 1:
                        continue
                    # legacy: samtools 0.1.x reported deletions with the following query base
                    qpos = qp + i if is_m else qp
                    if qpos >= qlen:
                        continue
                    q = np.int16(qual[s0 + qpos])
                    if q - qs_offset < min_bq:
                        rstat[3] += 1
                        continue
                    # mate overlap
                    if prev >= 0 or has_next[j]:
                        stored = -1
                        k = prev
                        while k >= 0:
                            if has_next[k]:
                                v = _lookup(mpos, mq, m_off[k], m_cnt[k], p)
                                if v >= 0:
                                    stored = v
                            k = mate_prev[k]
                        if stored >= 0:
                            if stored >= q:
                                rstat[4] += 1
                                continue
                        elif has_next[j]:
                            mpos[m_off[j] + m_cnt[j]] = p
                            mq[m_off[j] + m_cnt[j]] = q
                            m_cnt[j] += 1
                    # duplicates
                    if dk >= 0 and max_dup > 0:
                        dbuf[dbase + aidx + i] += 1
                        if dbuf[dbase + aidx + i] > max_dup:
                            is_dup[j] = True
                            rstat[5] += 1
                            continue
                    gene_last[p - chunk_start] = gene[j]
                    if qpos < lo or qpos >= hi:
                        rstat[6] += 1
                        continue
                    qb = seq[s0 + qpos]
                    rb = ref[p - chunk_start]
                    if qb == 4 or rb == 4:
                        continue
                    if wrong:
                        wrong_dir += 1
                        continue
                    if comp:
                        qb = 3 - qb
                    cov[p - chunk_start, strand] += 1
                    if drop:
                        rstat[8] += 1
                        continue
                    cnt[p - chunk_start, strand, qb] += 1
                    rstat[7] += 1
            if is_m:
                rp += ln
                qp += ln
                aidx += ln
            elif is_d:
                rp += ln
                aidx += ln
            elif op == 1 or op == 4:
                qp += ln
            elif op == 3:
                rp += ln
    return cov, cnt, gene_last, is_dup, wrong_dir, rstat, nchist


_NO_KMAX = np.zeros(0, dtype=np.int64)


def count_region(batch: ReadBatch, ref_codes: np.ndarray, start: int, end: int, p: CountParams,
                 ref_ext: np.ndarray | None = None, ext_start: int = 0):
    """Run the counting kernel for region ``[start, end)``; ``ref_codes`` covers exactly that region.
    The per read conversion filters on reference Cs need ``ref_ext``, the reference from
    ``ext_start`` covering all reads of the batch."""
    if ref_ext is None:
        ref_ext, ext_start = ref_codes, start
    return count_kernel(
        start, end, ref_codes,
        batch.start, batch.flag, batch.cig_off, batch.cig_ops, batch.cig_lens,
        batch.seq_off, batch.seq, batch.qual,
        batch.mate_prev, batch.has_next, batch.dup_key, batch.n_dup_keys, batch.gene,
        p.min_bq, p.qs_offset, p.max_dup, p.c_cutoff, p.gref, p.read_dir_fr,
        p.fskip5, p.fskip3, p.rskip5, p.rskip3, p.read_len, p.read_len2,
        C,  # the per read C cutoff counts C (G on minus strand) in both m5C and Aza mode
        p.legacy_del, p.legacy_edge,
        p.ref_mode, ref_ext, ext_start, p.kmax if p.kmax is not None else _NO_KMAX, p.clus_n, p.clus_w,
    )
