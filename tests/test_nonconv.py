"""Per read conversion filters: reference-aware C counting, binomial non-conversion test, clusters."""

import os

import numpy as np
import pysam
import pytest
from conftest import write_bam, write_fasta
from scipy.stats import binom

from merantk.call.caller import CallConfig, nonconv_kmax, run_call
from merantk.call.pileup import CountParams, count_region, encode, gather_reads

L = 200
REFC = [20, 24, 28, 32]  # 0-based reference Cs of the first window (reads start at 15)
REF2 = list("ATTAGTATAG" * 20)
for _p in REFC + [100, 110, 120, 130, 140, 150]:
    REF2[_p] = "C"
REF = "".join(REF2)


def _read(name, unconverted=(), mismatch=(), start=15, length=30):
    """Read of the reference: reference Cs are converted (T) except at ``unconverted``; ``mismatch``
    positions get a C where the reference has no C."""
    seq = []
    for p in range(start, start + length):
        b = REF[p]
        if b == "C":
            b = "C" if p in unconverted else "T"
        elif p in mismatch:
            b = "C"
        seq.append(b)
    return {"name": name, "flag": 0, "ref": "chr1", "pos": start, "seq": "".join(seq), "qual": 40}


def _count(tmp_path, reads, params, lo=0, hi=L, ext=True):
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": REF})
    bam = str(tmp_path / "x.bam")
    write_bam(bam, [("chr1", L)], reads)
    with pysam.AlignmentFile(bam) as b:
        batch = gather_reads(b, "chr1", lo, hi, track_dups=False, max_dup=0, want_gene=False, gene_names={})
    ref_all = encode(REF)
    return count_region(batch, ref_all[lo:hi], lo, hi, params, ref_all if ext else None, 0)


def test_reference_aware_count(tmp_path):
    # A: 4 unconverted reference Cs (over the cutoff of 3 in both modes);
    # B: all reference Cs converted, but 4 mismatching Cs -> over the cutoff only when counting read Cs
    reads = [_read(f"a{i}", unconverted=set(REFC)) for i in range(5)]
    reads += [_read(f"b{i}", mismatch={16, 17, 18, 19}) for i in range(5)]
    r_read = _count(tmp_path, reads, CountParams(c_cutoff=3))
    r_ref = _count(tmp_path, reads, CountParams(c_cutoff=3, ref_mode=True))
    assert r_read[5][1] == 10 and r_ref[5][1] == 5
    # nchist: reference Cs covered x unconverted Cs
    nch = r_ref[6]
    assert nch[4, 4] == 5 and nch[4, 0] == 5


def test_binomial_read_test(tmp_path):
    p0, alpha = 0.02, 1e-3
    kmax = nonconv_kmax(p0, alpha)
    assert kmax[0] == 1 and (np.diff(kmax) >= 0).all()
    for n in (4, 10, 30, 100):
        k = kmax[n]
        assert binom.sf(k - 1, n, p0) < alpha  # P(X >= k)
        assert k == 1 or binom.sf(k - 2, n, p0) >= alpha  # k - 1 is not significant
    assert kmax[4] == 3
    reads = [_read(f"x{i}", unconverted={20, 24, 28}) for i in range(4)]  # 3 of 4: dropped
    reads += [_read(f"y{i}", unconverted={20, 24}) for i in range(6)]  # 2 of 4: kept
    # the fixed cutoff is replaced: 3 unconverted Cs are fine for c_cutoff=3 but not for the test
    r = _count(tmp_path, reads, CountParams(c_cutoff=3, kmax=kmax))
    assert r[5][9] == 4 and r[5][1] == 0
    assert r[1][REFC[0], 0, 1] == 6  # the six kept reads still count their C at the first reference C


def test_cluster_filter(tmp_path):
    xs = [_read(f"x{i}", unconverted={20, 24, 28}) for i in range(4)]  # 3 Cs within 8 bases
    ys = [_read(f"y{i}", unconverted={20, 28, 32}) for i in range(6)]  # 3 Cs, but 12 bases apart
    r = _count(tmp_path, xs + ys, CountParams(c_cutoff=3, clus_n=3, clus_w=12))
    assert r[5][10] == 4  # only the clustered reads
    r2 = _count(tmp_path, xs + ys, CountParams(c_cutoff=3, clus_n=3, clus_w=13))
    assert r2[5][10] == 10  # a wider window catches both
    r0 = _count(tmp_path, xs + ys, CountParams(c_cutoff=3))
    assert r0[5][10] == 0


def test_chunk_edge_reads_judged_alike(tmp_path):
    # the same reads counted in one region and in two regions (reads crossing the edge are in both)
    reads = [_read(f"x{i}", unconverted={20, 24, 28}, start=15 + i) for i in range(6)]
    reads += [_read(f"z{i}", unconverted={100}, start=95 + i) for i in range(6)]
    kmax = nonconv_kmax(0.02, 1e-3)
    p = CountParams(c_cutoff=3, ref_mode=True, kmax=kmax, clus_n=3, clus_w=12)
    whole = _count(tmp_path, reads, p)
    a = _count(tmp_path, reads, p, 0, 25)
    b = _count(tmp_path, reads, p, 25, L)
    assert (whole[1][:25] == a[1]).all() and (whole[1][25:] == b[1]).all()
    assert whole[5][7] == a[5][7] + b[5][7]


def test_run_call_with_filters(tmp_path):
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": REF})
    bam = str(tmp_path / "x.bam")
    reads = [_read(f"x{i}", unconverted={20, 24, 28}) for i in range(5)]  # clustered
    reads += [_read(f"m{i}", unconverted={20}) for i in range(10)]
    reads += [_read(f"u{i}") for i in range(10)]
    write_bam(bam, [("chr1", L)], reads)
    out = str(tmp_path / "calls.txt")
    res = run_call(CallConfig(bam=bam, fasta=fa, out=out, gref=True, min_cov=5, min_c=1, conversion_rate=0.99,
                              read_nonconv_alpha=1e-3, c_cluster_n=3, c_cluster_w=12, c_count="ref"),
                   out=open(os.devnull, "w"))
    rows = {r[1]: r[2] for r in (ln.rstrip("\n").split("\t") for ln in open(res["stats_tsv"]))}
    assert any(k.startswith("skipped: too many unconverted reference Cs") for k in rows)
    assert rows["skipped: >= 3 unconverted Cs within 12 bases"] == "5"
    hist = [ln.split("\t") for ln in open(res["hist_tsv"]).read().splitlines()[1:]]
    assert sum(int(y) for n, _, y in hist if n == "read_unconverted") == 25


def test_local_background(tmp_path):
    # two regions with six reference Cs each; in region 1 every C is unconverted in a third of the
    # reads (a poorly converted window), in region 2 only the target C is
    ref = list("ATTAG" * 60)
    r1 = list(range(20, 80, 10))
    r2 = list(range(200, 260, 10))
    for p in r1 + r2:
        ref[p] = "C"
    ref = "".join(ref)
    target1, target2 = r1[2], r2[2]
    reads = []

    def mk(name, start, unconv):
        seq = "".join(("C" if p in unconv else "T") if ref[p] == "C" else ref[p] for p in range(start, start + 80))
        reads.append({"name": name, "flag": 0, "ref": "chr1", "pos": start, "seq": seq, "qual": 40})

    for i in range(20):
        mk(f"a{i}", 10, {p for k, p in enumerate(r1) if (i + k) % 3 == 0})
        mk(f"b{i}", 190, {target2} if i < 7 else set())
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": ref})
    bam = str(tmp_path / "x.bam")
    write_bam(bam, [("chr1", len(ref))], reads)

    def run(tag, **kw):
        out = str(tmp_path / f"{tag}.txt")
        run_call(CallConfig(bam=bam, fasta=fa, out=out, gref=True, min_cov=10, min_c=3, conversion_rate=0.99,
                            min_meth_rate=0.2, **kw), out=open(os.devnull, "w"))
        with open(out) as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
            rows = {int(r[1]): dict(zip(hdr, r, strict=False)) for r in (ln.rstrip("\n").split("\t") for ln in fh)}
        return hdr, rows

    h0, off = run("off")
    h1, on = run("on", local_bg=60)
    assert "localNC" not in h0 and h1[-1] == "localNC"
    assert off[target1 + 1]["C_count"] == off[target2 + 1]["C_count"] == "7"
    assert off[target1 + 1]["p-value_mState"] == off[target2 + 1]["p-value_mState"]
    # window of region 1: the other five Cs are unconverted in a third of the reads
    assert 0.25 < float(on[target1 + 1]["localNC"]) < 0.45
    assert float(on[target1 + 1]["p-value_mState"]) > float(on[target2 + 1]["p-value_mState"]) * 1e3
    # region 2 is unaffected (the window contains only well converted Cs besides the site)
    assert on[target2 + 1]["p-value_mState"] == off[target2 + 1]["p-value_mState"]


def test_counts_only_matches_call(tmp_path):
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": REF})
    gtf = str(tmp_path / "g.gtf")
    with open(gtf, "w") as fh:
        fh.write('chr1\tt\tgene\t1\t200\t.\t+\t.\tgene_id "g1"; gene_name "G1";\n')
    bam = str(tmp_path / "x.bam")
    reads = [_read(f"m{i}", unconverted={20, 24} if i < 8 else set()) for i in range(20)]
    write_bam(bam, [("chr1", L)], reads)
    out = str(tmp_path / "calls.txt")
    kw = dict(bam=bam, fasta=fa, gref=True, min_cov=10, min_c=3, conversion_rate=0.99, min_meth_rate=0.2,
              gtf=gtf, gene_conv_rate=True, local_bg=50, local_bg_min=5)
    res = run_call(CallConfig(out=out, **kw), out=open(os.devnull, "w"))
    assert os.path.exists(res["gene_cr_tsv"])
    called = [ln.rstrip("\n").split("\t") for ln in open(out) if not ln.startswith("#")]
    assert {r[1] for r in called} == {"21", "25"}
    sites = str(tmp_path / "sites.txt")
    with open(sites, "w") as fh:  # the called sites, a covered site that was not called, one without reads
        fh.write("#SeqID\trefPos\trefStrand\nchr1\t21\t+\nchr1\t25\t+\nchr1\t29\t+\nchr1\t101\t+\nchr1\t999\t+\n")
    cout = str(tmp_path / "counts.txt")
    run_call(CallConfig(out=cout, sites=sites, counts_only=True, gene_cr_table=res["gene_cr_tsv"], **kw),
             out=open(os.devnull, "w"))
    with open(cout) as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        rows = {r[1]: dict(zip(hdr, r, strict=True)) for r in (ln.rstrip("\n").split("\t") for ln in fh)}
    assert set(rows) == {"21", "25", "29", "101"}  # 999 is outside of the sequence
    for r in called:  # same counts and the same conversion rate as in the call
        c = rows[r[1]]
        assert (c["cov"], c["C_count"]) == (r[4], r[5])
        assert c["CR"] == r[9]
    assert rows["29"]["C_count"] == "0" and rows["29"]["conv_count"] == "20"
    assert rows["101"]["cov"] == "0" and rows["101"]["refBase"] == "C"


def test_gene_conv_rate_zg(tmp_path):
    """--gene-conv-rate without a GTF, using the ZG tag (meRanT/transcriptome alignments): the per gene
    background is estimated from the gene the read was aligned to, not from a GTF position lookup."""
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": REF})
    reads = []
    # gene GA: well converted except the candidate site (20, 24)
    for i in range(20):
        r = _read(f"a{i}", unconverted={20, 24} if i < 8 else set(), start=15, length=30)
        r["tags"] = {"ZG": "GA"}
        reads.append(r)
    # gene GB: the same candidate rate at 150, but a noisy background at 100/110 (<= c_cutoff unconverted
    # reference Cs per read, so the background reads are not themselves dropped by the per read filter)
    for i in range(20):
        unconv = ({150} if i < 8 else set()) | ({100, 110} if i < 10 else set())
        r = _read(f"b{i}", unconverted=unconv, start=95, length=60)
        r["tags"] = {"ZG": "GB"}
        reads.append(r)
    bam = str(tmp_path / "x.bam")
    write_bam(bam, [("chr1", L)], reads)
    out = str(tmp_path / "calls.txt")
    kw = dict(bam=bam, fasta=fa, tref=True, have_zg=True, min_cov=10, min_c=3, conversion_rate=0.99,
              min_meth_rate=0.2, gene_conv_rate=True)
    res = run_call(CallConfig(out=out, **kw), out=open(os.devnull, "w"))  # no CallError: --zg needs no --gtf
    assert os.path.exists(res["gene_cr_tsv"])
    cr = {}
    with open(res["gene_cr_tsv"]) as fh:
        next(fh)
        for line in fh:
            g, _c, _ct, rate = line.rstrip("\n").split("\t")[:4]
            cr[g] = float(rate)
    assert set(cr) == {"GA", "GB"}  # gene *names*, not GTF ids
    assert cr["GB"] < cr["GA"]  # GB's extra unconverted background lowers its conversion rate

    called = [ln.rstrip("\n").split("\t") for ln in open(out) if not ln.startswith("#")]
    rows = {int(r[1]): dict(zip(("pos", "x", "strand", "ref", "cov", "C_count", "rate", "mut_nr", "mut_rate",
                                "cr"), r, strict=False)) for r in called}
    hdr = open(out).readline().lstrip("#").rstrip("\n").split("\t")
    rows = {int(r[hdr.index("refPos")]): dict(zip(hdr, r, strict=True)) for r in called}
    assert {21, 151} <= set(rows)
    # same supporting counts and rate, but GB's noisier background makes its site less significant
    assert rows[21]["C_count"] == rows[151]["C_count"] and rows[21]["geneName"] == "GA" \
        and rows[151]["geneName"] == "GB"
    assert float(rows[151]["p-value_mState"]) > float(rows[21]["p-value_mState"])

    # counts-only with the gene_cr_table reuses the same (name-keyed) per-gene rates
    sites = str(tmp_path / "sites.txt")
    with open(sites, "w") as fh:
        fh.write("#SeqID\trefPos\trefStrand\nchr1\t21\t+\nchr1\t151\t+\n")
    cout = str(tmp_path / "counts.txt")
    run_call(CallConfig(out=cout, sites=sites, counts_only=True, gene_cr_table=res["gene_cr_tsv"], **kw),
             out=open(os.devnull, "w"))
    with open(cout) as fh:
        chdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        crows = {r[1]: dict(zip(chdr, r, strict=True)) for r in (ln.rstrip("\n").split("\t") for ln in fh)}
    assert crows["21"]["geneName"] == "GA" and crows["151"]["geneName"] == "GB"
    assert abs(float(crows["21"]["CR"]) - cr["GA"]) < 1e-3  # counts.txt rounds CR to 3 significant digits
    assert abs(float(crows["151"]["CR"]) - cr["GB"]) < 1e-3


def test_fisher_against_background_counts(tmp_path):
    """--fisher tests a per-site background (gene, local window) against its observed counts, not against
    floor(cov * background), which rounds a background of a few per mille to 0 unconverted Cs; the global
    --conversion-rate keeps the expected counts (meRanTK 1.x)."""
    from scipy.stats import fisher_exact

    ref = list("ATTAG" * 40)
    cs = list(range(20, 180, 10))  # 16 reference Cs, the target in the middle
    for p in cs:
        ref[p] = "C"
    ref = "".join(ref)
    target = cs[8]
    reads = []
    for i in range(40):  # target unconverted in 12/40 reads, the other Cs in 2/40 reads each (5%)
        unconv = ({target} if i < 12 else set()) | {p for k, p in enumerate(cs) if p != target and (i + k) % 20 == 0}
        seq = "".join(("C" if p in unconv else "T") if ref[p] == "C" else ref[p] for p in range(10, 190))
        reads.append({"name": f"r{i}", "flag": 0, "ref": "chr1", "pos": 10, "seq": seq, "qual": 40})
    fa = str(tmp_path / "ref.fa")
    write_fasta(fa, {"chr1": ref})
    bam = str(tmp_path / "x.bam")
    write_bam(bam, [("chr1", len(ref))], reads)
    gtf = str(tmp_path / "g.gtf")
    with open(gtf, "w") as fh:
        fh.write(f'chr1\tt\tgene\t1\t{len(ref)}\t.\t+\t.\tgene_id "g1"; gene_name "G1";\n')

    def p_state(tag, **kw):
        out = str(tmp_path / f"{tag}.txt")
        run_call(CallConfig(bam=bam, fasta=fa, out=out, gref=True, min_cov=10, min_c=3, conversion_rate=0.99,
                            min_meth_rate=0.1, fisher=True, c_cutoff=20, **kw), out=open(os.devnull, "w"))
        with open(out) as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
            rows = {int(r[1]): dict(zip(hdr, r, strict=False)) for r in (ln.rstrip("\n").split("\t") for ln in fh)}
        return float(rows[target + 1]["p-value_mState"])

    site = [[12, 28]]
    other = 2 * (len(cs) - 1)  # unconverted Cs at the other reference Cs (each C: 2 of 40 reads)
    # global conversion rate: expected counts floor(40 * 0.01) = 0, as in meRanTK 1.x
    assert p_state("global") == pytest.approx(fisher_exact(site + [[0, 40]])[1], rel=1e-5)
    # gene background: the gene's counts without the site's own
    g = p_state("gene", gtf=gtf, gene_conv_rate=True)
    assert g == pytest.approx(fisher_exact(site + [[other, 40 * (len(cs) - 1) - other]])[1], rel=1e-5)
    # local window (+-25 bases: the two reference Cs on either side), its 5% exceeds the global 1%
    win = [p for p in cs if p != target and abs(p - target) <= 25]
    lc = 2 * len(win)
    loc = p_state("local", local_bg=25, local_bg_min=20)
    assert loc == pytest.approx(fisher_exact(site + [[lc, 40 * len(win) - lc]])[1], rel=1e-5)
    # the expected-count row has only cov observations, the gene background 600: despite its higher rate
    # (5% vs 1%) the test against it is the more powerful one
    assert g < p_state("global")
