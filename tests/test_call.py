import os

import numpy as np
import pysam
from conftest import write_bam, write_fasta

from merantk.call.caller import CallConfig, read_bed_regions, run_call
from merantk.call.pileup import CountParams, count_region, encode, gather_reads

REF = "TTAGATTAGT" * 3 + "TTACGTTAGT" + "TTAGATTAGT" * 6  # single C at position 34 (1-based)
CPOS = REF.index("C") + 1


def _make(tmp_path, reads, refs=None):
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": REF})
    bam = str(tmp_path / "x.bam")
    write_bam(bam, refs or [("chr1", len(REF))], reads)
    return fa, bam


def _read(name, seq_c, start=20, flag=0, qual=40, length=30):
    seq = list(REF[start:start + length])
    seq[CPOS - 1 - start] = seq_c
    return {"name": name, "flag": flag, "ref": "chr1", "pos": start, "seq": "".join(seq), "qual": qual}


def _rows(path):
    with open(path) as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh if not ln.startswith("#")]


def test_call_site(tmp_path):
    reads = [_read(f"m{i}", "C") for i in range(12)] + [_read(f"u{i}", "T") for i in range(8)]
    fa, bam = _make(tmp_path, reads)
    out = str(tmp_path / "calls.txt")
    res = run_call(CallConfig(bam=bam, fasta=fa, out=out, gref=True, min_cov=5, conversion_rate=0.99,
                              seq_context=2, bed63=True, narrow_peak=True, fdr=0.05),
                   out=open(os.devnull, "w"))
    rows = _rows(out)
    assert len(rows) == 1
    r = rows[0]
    assert r[0:4] == ["chr1", str(CPOS), "+", "C"]
    assert r[4] == "20" and r[5] == "12" and r[6] == "0.600" and r[13] == "M"
    assert r[19] == REF[CPOS - 3:CPOS - 1].lower() + "C" + REF[CPOS:CPOS + 2].lower()
    assert res["totals"]["refC"] == 1
    assert os.path.exists(str(tmp_path / "calls.bed"))
    bed = open(str(tmp_path / "calls.bed")).read().split("\t")
    assert bed[1] == str(CPOS - 1) and bed[6] == "60"
    # summary table
    tsv = [ln.rstrip("\n").split("\t") for ln in open(res["stats_tsv"])]
    assert tsv[0] == ["section", "metric", "value", "percent"]
    m = {row[1]: row[2] for row in tsv[1:]}
    assert m["alignments evaluated"] == "20"
    assert m["candidate sites"] == "1" and m["significant at FDR 0.05"] == "1"
    assert m["covered (>= 1 read)"] == "1"
    # plot and histogram table
    assert os.path.getsize(res["stats_plot"]) > 0
    h = [ln.rstrip("\n").split("\t") for ln in open(res["hist_tsv"])][1:]
    assert sum(int(y) for n, _, y in h if n == "m_sites_meth_rate_fdr") == 1


def test_minus_strand_and_c_cutoff(tmp_path):
    # reversed first mates belong to the minus strand in fr libraries (genome mode)
    reads = [_read(f"r{i}", "C", flag=16) for i in range(10)]
    fa, bam = _make(tmp_path, reads)
    out = str(tmp_path / "calls.txt")
    run_call(CallConfig(bam=bam, fasta=fa, out=out, gref=True, min_cov=5, report_up=True, min_mut_rate=0.5),
             out=open(os.devnull, "w"))
    rows = _rows(out)
    # minus strand reference base at the C is G, all reads show C (complement G) -> nothing reported
    assert all(r[2] == "-" for r in rows)


def test_quality_and_dup_filter(tmp_path):
    reads = [_read(f"m{i}", "C") for i in range(10)] + [_read(f"q{i}", "C", qual=10) for i in range(10)]
    fa, bam = _make(tmp_path, reads)
    with pysam.AlignmentFile(bam) as b, pysam.FastaFile(fa) as f:
        ref = encode(f.fetch("chr1").upper())
        batch = gather_reads(b, "chr1", 0, len(REF), track_dups=True, max_dup=3, want_gene=False,
                             gene_names={})
        cov, cnt, _, is_dup, *_ = count_region(batch, ref, 0, len(REF), CountParams(max_dup=3, c_cutoff=5))
    # all 20 reads are duplicates (same start/cigar/flag); low quality ones are dropped first
    assert cnt[CPOS - 1, 0].sum() == 3
    assert is_dup.sum() == 7


def test_mate_overlap_counted_once(tmp_path):
    r1 = _read("p", "C", start=20, flag=1 | 2 | 32 | 64)
    r2 = _read("p", "C", start=25, flag=1 | 2 | 16 | 128)
    r1["mpos"], r2["mpos"] = 25, 20
    fa, bam = _make(tmp_path, [r1, r2])
    with pysam.AlignmentFile(bam) as b, pysam.FastaFile(fa) as f:
        ref = encode(f.fetch("chr1").upper())
        batch = gather_reads(b, "chr1", 0, len(REF), track_dups=False, max_dup=0, want_gene=False,
                             gene_names={})
        cov, cnt, *_ = count_region(batch, ref, 0, len(REF), CountParams(c_cutoff=5))
    assert cov[CPOS - 1].sum() == 1


def test_edge_skip(tmp_path):
    # C at read position 0 of forward reads is skipped with fskip5=1
    reads = [_read(f"m{i}", "C", start=CPOS - 1) for i in range(6)]
    fa, bam = _make(tmp_path, reads)
    with pysam.AlignmentFile(bam) as b, pysam.FastaFile(fa) as f:
        ref = encode(f.fetch("chr1").upper())
        batch = gather_reads(b, "chr1", 0, len(REF), track_dups=False, max_dup=0, want_gene=False,
                             gene_names={})
        _, cnt0, *_ = count_region(batch, ref, 0, len(REF), CountParams(c_cutoff=5))
        _, cnt1, *_ = count_region(batch, ref, 0, len(REF), CountParams(c_cutoff=5, fskip5=1, read_len=30))
    assert cnt0[CPOS - 1, 0, 1] == 6
    assert cnt1[CPOS - 1, 0].sum() == 0


def test_bed_regions_merge(tmp_path):
    p = tmp_path / "r.bed"
    p.write_text("chr1\t10\t20\nchr1\t15\t30\nchr1\t40\t50\n")
    assert read_bed_regions(str(p)) == {"chr1": [(10, 30), (40, 50)]}


def test_parallel_equals_serial(tmp_path):
    reads = [_read(f"m{i}", "C") for i in range(12)] + [_read(f"u{i}", "T") for i in range(8)]
    fa, bam = _make(tmp_path, reads)
    o1, o2 = str(tmp_path / "a.txt"), str(tmp_path / "b.txt")
    kw = dict(bam=bam, fasta=fa, gref=True, min_cov=5, conversion_rate=0.99, region_size=17)
    run_call(CallConfig(out=o1, procs=1, **kw), out=open(os.devnull, "w"))
    run_call(CallConfig(out=o2, procs=3, **kw), out=open(os.devnull, "w"))
    assert open(o1).read() == open(o2).read()
    assert np.array(_rows(o1)).shape[0] == 1


def test_read_length_estimation(tmp_path):
    from merantk.call.caller import estimate_read_length
    from merantk.call.cli import parse_read_length

    r1 = [_read(f"a{i}", "C", flag=1 | 64, length=30 - i % 5) for i in range(10)]
    r2 = [_read(f"a{i}", "C", flag=1 | 16 | 128, start=25, length=25 - i % 3) for i in range(10)]
    h = _read("h", "C", length=28)
    h["cigar"] = "28M4H"  # hard clipped bases count towards the original length
    fa, bam = _make(tmp_path, r1 + r2 + [h])
    assert estimate_read_length(bam) == (32, 25)
    assert parse_read_length("auto") == (None, None)
    assert parse_read_length("150") == (150, 150)
    assert parse_read_length("151,141") == (151, 141)


def test_read_length_per_mate_in_kernel(tmp_path):
    # mate 2 read of 25 bases with original length 30: 5 bases were trimmed, so a 3' skip of 5 is
    # already done and the C at the 3' end (left end of the reversed read) still counts
    r2 = _read("m", "C", flag=1 | 16 | 128, start=CPOS - 1, length=25)
    fa, bam = _make(tmp_path, [r2])
    with pysam.AlignmentFile(bam) as b, pysam.FastaFile(fa) as f:
        ref = encode(f.fetch("chr1").upper())
        batch = gather_reads(b, "chr1", 0, len(REF), track_dups=False, max_dup=0, want_gene=False,
                             gene_names={})
        p = dict(c_cutoff=5, rskip3=5, read_len=100)
        _, kept, *_ = count_region(batch, ref, 0, len(REF), CountParams(read_len2=30, **p))
        _, skipped, *_ = count_region(batch, ref, 0, len(REF), CountParams(read_len2=25, **p))
    assert kept[CPOS - 1].sum() == 1
    assert skipped[CPOS - 1].sum() == 0
