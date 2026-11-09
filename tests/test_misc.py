import gzip

import pytest

from merantk.align.genome import _decide, extract_splice_sites
from merantk.annotate.annotate import AnnotateConfig, run_annotate
from merantk.cli import legacy, main
from merantk.compare.compare import CompareConfig, run_compare
from merantk.core.seq import (
    FqRec,
    detect_qual_offset,
    directionality_ok,
    illumina_passed,
    read_fastq,
    revcomp,
)
from merantk.util.tools import size_factors


def test_revcomp():
    assert revcomp("ACGTN") == "NACGT"


def test_fastq_reader_gz(tmp_path):
    p = tmp_path / "r.fastq.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("@r1/1 1:N:0:ACGT\nacgt\n+\nIIII\n@r2 1:Y:0:A\nACGG\n+\n####\n")
    recs = list(read_fastq(str(p)))
    assert [r.name() for r in recs] == ["r1", "r2"]
    assert recs[0].seq == b"ACGT"
    assert illumina_passed(recs[0].head) and not illumina_passed(recs[1].head)
    assert detect_qual_offset(str(p)) == 33
    with pytest.raises(ValueError):
        list(read_fastq(str(tmp_path / "x.txt")))


def test_directionality():
    assert directionality_ok(b"TTTTGAGATTT", False)
    assert not directionality_ok(b"CCCCAAAT", False)
    assert not directionality_ok(b"GGGGTTTA", True)
    assert FqRec(b"@x", b"A", b"+", b"I").text() == b"@x\nA\n+\nI\n"


def _a(score):
    return (["r", "0", "c", "1", "60", "5M", "*", "0", "0", "AAAAA", "IIIII", f"AS:i:{score}"], (0, 0))


def _s(a):
    return int(a[0][11].split(":")[2])


def test_decide_rules():
    u, f = _decide([_a(0)], [], _s)
    assert u and [g for g, _ in f] == ["C2T"]
    u, f = _decide([_a(0), _a(-1)], [], _s)
    assert not u and len(f) == 2
    u, f = _decide([_a(0)], [_a(-5)], _s)
    assert u and f[0][0] == "C2T"
    u, f = _decide([_a(-5)], [_a(-5)], _s)
    assert not u and len(f) == 2
    # single C2T hit scoring better than all G2A hits stays unique
    u, f = _decide([_a(0)], [_a(-3), _a(-8)], _s)
    assert u and len(f) == 1
    # otherwise G2A hits scoring at least as good plus the C2T hit are multi mappers
    u, f = _decide([_a(-3)], [_a(-3), _a(-8), _a(0)], _s)
    assert not u and [g for g, _ in f] == ["G2A", "G2A", "C2T"]


def test_splice_sites(tmp_path):
    g = tmp_path / "a.gtf"
    g.write_text(
        'c1\ts\texon\t100\t200\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        'c1\ts\texon\t203\t300\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        'c1\ts\texon\t400\t500\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
    out = extract_splice_sites(str(g), str(tmp_path / "ss.txt"))
    assert open(out).read() == "c1\t299\t399\t+\n"


def test_annotate_nested_and_strand(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text("c1\ts\tgene\t100\t1000\t.\t+\t.\tID=g1;Name=G1\n"
                   "c1\ts\tgene\t200\t300\t.\t+\t.\tID=g2;Name=G2\n"
                   "c1\ts\tgene\t250\t260\t.\t-\t.\tID=g3;Name=G3\n")
    tab = tmp_path / "t.txt"
    tab.write_text("#SeqID\trefPos\trefStrand\nc1\t255\t+\nc1\t255\t+\nc1\t255\t.\n"
                   "c2\t5\t+\nc1\t99\t+\n")
    out = tmp_path / "o.txt"
    run_annotate(AnnotateConfig(gff=str(gff), tab=str(tab), features="gene", out=str(out)))
    lines = out.read_text().splitlines()
    assert lines[0].endswith("\tgene")
    assert lines[1].endswith("gene:G1,G2;")
    assert lines[3].endswith("gene:G1,G2,G3;")
    assert lines[4].endswith("gene:no_feature;")
    assert lines[5].endswith("gene:no_feature;")


def _calls(path, rows):
    hdr = ("#SeqID\trefPos\trefStrand\trefBase\tcov\tC_count\tmethRate\tmut_count\tmutRate\tCR\tSNR\t"
           "CalledBase\tCB_count\tstate\t95_CI_lower\t95_CI_upper\tp-value_mState\tp-value_mRate\tscore\t"
           "seqContext\tgeneName\tcandidateName\n")
    with open(path, "w") as fh:
        fh.write(hdr)
        for c, p, cov, m in rows:
            fh.write(f"{c}\t{p}\t+\tC\t{cov}\t{m}\t{m / cov:.3f}\t0\t0\t1\t1\tC\t{m}\tM\t0.1\t0.9\t1e-5\t0.5"
                     "\t1\tC\t-\tx\n")


def test_compare_fisher(tmp_path):
    _calls(tmp_path / "a.txt", [("c1", 10, 50, 45), ("c1", 20, 30, 10)])
    _calls(tmp_path / "b.txt", [("c1", 10, 50, 5), ("c1", 30, 30, 10)])
    res = run_compare(CompareConfig(files_a=[str(tmp_path / "a.txt")], files_b=[str(tmp_path / "b.txt")],
                                    out_dir=str(tmp_path / "o"), sig=0.05))
    assert res["counts"] == {"uniq_a": 1, "uniq_b": 1, "tested": 1, "significant": 1, "fdr_significant": 1}
    row = (tmp_path / "o" / "intersect_conditionA_conditionB.txt").read_text().splitlines()[1].split("\t")
    # p-value columns are located through the header; log2(0.9 / 0.1)
    assert row[9] == "0.900" and row[10] == "1e-5" and row[-1] == "3.170"


def test_size_factors(tmp_path):
    p = tmp_path / "c.txt"
    p.write_text("g1\t10\t20\ng2\t30\t60\ng3\t0\t5\n__nofeature\t1\t1\n")
    sf = size_factors(str(p), ["a", "b"])
    assert sf["a"] == pytest.approx(2 ** -0.5) and sf["b"] == pytest.approx(2 ** 0.5)


def test_cli_parsers():
    p = main.build()
    a = p.parse_args(["call", "-s", "x.bam", "-f", "r.fa", "--gref", "--min-base-qual", "20"])
    assert a.min_base_q == 20 and a.gref
    a = p.parse_args(["gs", "align", "-f", "a.fq", "--star-opt", "outFilterScoreMinOverLread=0.4"])
    assert a.star_opt == ["outFilterScoreMinOverLread=0.4"]


def test_legacy_options(monkeypatch):
    seen = {}
    import merantk.call.cli as ccli

    monkeypatch.setattr(ccli, "run_call", lambda cfg: seen.setdefault("cfg", cfg))
    assert legacy.meRanCall(["-s", "x.bam", "-f", "r.fa", "-gref", "-o", "o.txt", "-mBQ", "20", "-sc", "10",
                             "-sc", "5", "-cr", "0.99", "-exSeqID", "chrM", "-fdrRate", "-bed63"]) == 0
    cfg = seen["cfg"]
    assert cfg.min_base_q == 20 and cfg.seq_context == 5 and cfg.conversion_rate == 0.99
    assert cfg.exclude_seq_ids == ["chrM"] and cfg.fdr_rate and cfg.bed63 and cfg.gref


@pytest.mark.parametrize("cmd", [["call"], ["compare"], ["annotate"], ["t", "align"], ["t", "mkbsidx"],
                                 ["gh", "align"], ["gh", "mkbsidx"], ["gs", "align"], ["gs", "mkbsidx"],
                                 ["util", "size-factors"], ["util", "refseq2gene"]])
def test_help_renders(cmd, capsys):
    with pytest.raises(SystemExit) as e:
        main.build().parse_args([*cmd, "--help"])
    assert e.value.code == 0
    assert "usage:" in capsys.readouterr().out


def test_sorted_bam_writer_without_samtools(tmp_path, monkeypatch):
    import pysam

    from merantk.core import bam as B

    monkeypatch.setattr(B.shutil, "which", lambda _: None)
    hdr = ["@HD\tVN:1.6\n", "@SQ\tSN:c\tLN:100\n"]
    w = B.SortedBamWriter(str(tmp_path / "o.bam"), hdr)
    w.write([f"r{p}\t0\tc\t{p}\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n" for p in (50, 3, 20)])
    path = w.close()
    with pysam.AlignmentFile(path) as b:
        assert [r.reference_start for r in b] == [2, 19, 49]
    assert B.mapped_counts(path) == {"c": 3}


def _fq(path, seqs):
    with open(path, "w") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    return str(path)


def test_strandedness(tmp_path):
    from merantk.align.engine import AlignConfig, AlignError, apply_strandedness, co_line

    sense = _fq(tmp_path / "s.fastq", ["TTAGATTGAGTTAGGA"] * 20)  # converted RNA strand: no C
    anti = _fq(tmp_path / "a.fastq", ["TCCTAACTCAATCTAA"] * 20)  # its complement: no G
    mixed = _fq(tmp_path / "m.fastq", ["ACGTACGTACGT"] * 20)

    cfg = AlignConfig(fastq_fwd=[sense])
    assert apply_strandedness(cfg) == "fr" and cfg.fastq_fwd == [sense] and cfg.strandedness == "forward"
    cfg = AlignConfig(fastq_fwd=[anti])
    assert apply_strandedness(cfg) == "rf" and cfg.fastq_rev == [anti] and not cfg.fastq_fwd
    assert "meRanTK:read_dir=rf" in co_line(cfg)
    # paired-end reverse library: mates swapped so that the sense reads are converted C->T
    cfg = AlignConfig(fastq_fwd=[anti], fastq_rev=[sense])
    assert apply_strandedness(cfg) == "fr" and cfg.fastq_fwd == [sense] and cfg.fastq_rev == [anti]
    # explicit setting is not checked
    cfg = AlignConfig(fastq_fwd=[sense], strandedness="reverse")
    assert apply_strandedness(cfg) == "rf" and cfg.fastq_rev == [sense]
    with pytest.raises(AlignError, match="Cannot infer"):
        apply_strandedness(AlignConfig(fastq_fwd=[mixed]))
    # untrimmed short inserts: the (G rich, unconverted) adapter read-through is ignored
    untrimmed = _fq(tmp_path / "u.fastq", ["TCCTAACTCAAT" + "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"] * 20)
    cfg = AlignConfig(fastq_fwd=[untrimmed])
    assert apply_strandedness(cfg) == "rf"


def test_call_read_dir_from_header(tmp_path):
    import pysam

    from merantk.call.caller import bam_read_dir

    p = str(tmp_path / "x.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c", "LN": 10}],
           "CO": ["meRanTK:read_dir=rf\tstrandedness=reverse\tlibrary=single"]}
    with pysam.AlignmentFile(p, "wb", header=hdr):
        pass
    assert bam_read_dir(p) == "rf"
