"""End-to-end tests of the aligners on simulated bisulfite reads (need bowtie2 / hisat2 on PATH)."""

import os
import random
import shutil
from collections import Counter

import pysam
import pytest

from merantk.align.genome import GenomeConfig, mkbsidx_hisat2
from merantk.align.genome import align as galign
from merantk.align.transcriptome import TConfig, bowtie2_command, mkbsidx
from merantk.align.transcriptome import align as talign
from merantk.core.seq import revcomp

pytestmark = pytest.mark.aligner

COMP = str.maketrans("ACGT", "TGCA")


def _genome(rng, n=8000):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _bs(seq, methylated):
    """Bisulfite convert all C not listed in ``methylated`` (positions relative to seq)."""
    return "".join("T" if b == "C" and i not in methylated else b for i, b in enumerate(seq))


def _write_fq(path, reads):
    with open(path, "w") as fh:
        for name, s in reads:
            fh.write(f"@{name}\n{s}\n+\n{'I' * len(s)}\n")


@pytest.fixture(scope="module")
def ref(tmp_path_factory):
    rng = random.Random(1)
    d = tmp_path_factory.mktemp("ref")
    g = _genome(rng)
    fa = d / "ref.fa"
    fa.write_text(">chrT\n" + "\n".join(g[i:i + 60] for i in range(0, len(g), 60)) + "\n")
    return str(fa), g


def _se_reads(g, rng, n=200, length=60, minus=False):
    reads = []
    for i in range(n):
        p = rng.randrange(0, len(g) - length)
        frag = g[p:p + length]
        if minus:  # RNA from the minus strand
            frag = revcomp(frag)
        reads.append((f"r{i}", _bs(frag, set())))
    return reads


@pytest.mark.skipif(shutil.which("bowtie2") is None, reason="bowtie2 not installed")
def test_transcriptome_se(tmp_path, ref):
    fa, g = ref
    idx = mkbsidx(fa, str(tmp_path / "idx"), 1)
    (tmp_path / "map.txt").write_text(f"chrT\tGENE\t{len(g)}\n")
    reads = _se_reads(g, random.Random(2))
    _write_fq(tmp_path / "r.fastq", reads)
    res = talign(TConfig(fastq_fwd=[str(tmp_path / "r.fastq")], out_dir=str(tmp_path / "o"), sam="t.sam",
                         index=idx, id2gene=str(tmp_path / "map.txt"), qs_offset=33, unmapped=True,
                         mbias_plot=True))
    assert res["stats"]["uniqGeneUniqTranscript"] >= 190
    orig = dict(reads)
    with pysam.AlignmentFile(res["bam"]) as b:
        for r in b:
            assert r.query_sequence == orig[r.query_name]
            assert r.get_tag("ZG") == "GENE"
            # the original (unconverted) read is aligned to the C->T converted transcript
            assert not r.is_reverse


@pytest.mark.skipif(shutil.which("hisat2") is None, reason="hisat2 not installed")
def test_genome_hisat2_se_and_pe(tmp_path, ref):
    fa, g = ref
    mkbsidx_hisat2(fa, str(tmp_path / "idx"), 2)
    rng = random.Random(3)
    plus = _se_reads(g, rng, 100)
    minus = [(f"m{n}", s) for n, s in _se_reads(g, rng, 100, minus=True)]
    _write_fq(tmp_path / "r.fastq", plus + minus)
    res = galign(GenomeConfig(aligner="hisat2", fastq_fwd=[str(tmp_path / "r.fastq")],
                              out_dir=str(tmp_path / "o"), sam="g.sam", idx_dir=str(tmp_path / "idx"),
                              qs_offset=33, make_bg=True, threads=2))
    st = Counter(res["stats"])
    assert st["uniqMapper"] >= 180
    # every read has exactly one outcome
    assert st["u_unique"] + st["u_multi"] + st["u_unaligned"] + st["u_filtered"] == 200
    assert st["u_plus"] + st["u_minus"] == st["u_unique"]
    rows = {r.split("\t")[1]: r.split("\t")[2] for r in open(res["stats_tsv"]).read().splitlines()[1:]}
    assert rows["reads aligned"] == "200" and int(rows["uniquely aligned"]) == st["u_unique"]
    assert os.path.getsize(res["stats_plot"]) > 0
    h = [ln.split("\t") for ln in open(res["hist_tsv"]).read().splitlines()[1:]]
    assert sum(int(y) for n, _, y in h if n == "nm_per_alignment") == st["m_records"]
    orig = dict(plus + minus)
    with pysam.AlignmentFile(res["bam"]) as b:
        for r in b:
            assert r.query_sequence == (revcomp(orig[r.query_name]) if r.is_reverse else orig[r.query_name])
            # + strand RNA on the C2T genome (forward), - strand RNA on the G2A genome (reverse)
            assert r.get_tag("YG") == ("C2T" if r.query_name.startswith("r") else "G2A")
            assert r.is_reverse == r.query_name.startswith("m")
    assert os.path.getsize(res["bg"]) > 0

    # paired end: mate 1 is the RNA strand, mate 2 the reverse complement
    pe1, pe2 = [], []
    for i in range(100):
        p = rng.randrange(0, len(g) - 200)
        frag = _bs(g[p:p + 200], set())
        pe1.append((f"p{i}", frag[:70]))
        pe2.append((f"p{i}", revcomp(frag)[:70]))
    _write_fq(tmp_path / "r1.fastq", pe1)
    _write_fq(tmp_path / "r2.fastq", pe2)
    res = galign(GenomeConfig(aligner="hisat2", fastq_fwd=[str(tmp_path / "r1.fastq")],
                              fastq_rev=[str(tmp_path / "r2.fastq")], out_dir=str(tmp_path / "o"),
                              sam="pe.sam", idx_dir=str(tmp_path / "idx"), qs_offset=33,
                              fix_mate_overlap=True))
    assert res["stats"]["uniqMapper"] >= 190
    st = Counter(res["stats"])
    assert st["u_unique"] + st["u_multi"] + st["u_unaligned"] + st["u_filtered"] == 100
    assert st["u_pair_both"] + st["u_pair_single"] == st["u_unique"]
    with pysam.AlignmentFile(res["bam"]) as b:
        for r in b:
            assert r.get_tag("YR") == ("C2T" if r.is_read1 else "G2A")


@pytest.mark.skipif(shutil.which("bowtie2") is None, reason="bowtie2 not installed")
def test_transcriptome_pe_overlap(tmp_path, ref):
    fa, g = ref
    idx = mkbsidx(fa, str(tmp_path / "idx"), 1)
    (tmp_path / "map.txt").write_text(f"chrT\tGENE\t{len(g)}\n")
    rng = random.Random(5)
    pe1, pe2 = [], []
    for i in range(100):
        p = rng.randrange(0, len(g) - 120)
        frag = _bs(g[p:p + 120], set())
        pe1.append((f"p{i}", frag[:80]))
        pe2.append((f"p{i}", revcomp(frag)[:80]))
    _write_fq(tmp_path / "r1.fastq", pe1)
    _write_fq(tmp_path / "r2.fastq", pe2)
    res = talign(TConfig(fastq_fwd=[str(tmp_path / "r1.fastq")], fastq_rev=[str(tmp_path / "r2.fastq")],
                         out_dir=str(tmp_path / "o"), sam="pe.sam", index=idx, id2gene=str(tmp_path / "map.txt"),
                         qs_offset=33, fix_mate_overlap=True))
    assert res["stats"]["uniqGeneUniqTranscript"] >= 190
    with pysam.AlignmentFile(res["bam"]) as b:
        pairs = {}
        for r in b:
            pairs.setdefault(r.query_name, []).append(r)
        for rs in pairs.values():
            if len(rs) != 2:
                continue
            a, c = sorted(rs, key=lambda x: x.reference_start)
            # overlap (40 bases) removed: the mates now abut
            assert a.reference_end == c.reference_start
            assert a.get_tag("NM") == 0 and c.get_tag("NM") == 0


def test_bowtie2_command_mode():
    """bowtie2 mode flag and its --min-score fallback (local is the default, see MIGRATION.md)."""
    base = TConfig(index="idx", threads=4)
    assert base.mode == "local"
    cmd = bowtie2_command(base, ["r.fastq"])
    assert "--local" in cmd and "--end-to-end" not in cmd
    assert cmd[cmd.index("--min-score") + 1] == "G,20,8"

    cmd = bowtie2_command(TConfig(index="idx", threads=4, mode="end-to-end"), ["r.fastq"])
    assert "--end-to-end" in cmd and "--local" not in cmd
    assert cmd[cmd.index("--min-score") + 1] == "L,-0.4,-0.4"

    # an explicit --min-score overrides the per-mode default in either mode
    cmd = bowtie2_command(TConfig(index="idx", threads=4, min_score="C,10,0"), ["r.fastq"])
    assert cmd[cmd.index("--min-score") + 1] == "C,10,0"


@pytest.mark.skipif(shutil.which("hisat2") is None, reason="hisat2 not installed")
def test_no_sam_files_written(tmp_path, ref):
    fa, g = ref
    mkbsidx_hisat2(fa, str(tmp_path / "idx"), 2)
    _write_fq(tmp_path / "r.fastq", _se_reads(g, random.Random(9), 50))
    out = tmp_path / "o"
    res = galign(GenomeConfig(aligner="hisat2", fastq_fwd=[str(tmp_path / "r.fastq")], out_dir=str(out),
                              sam="x.sam", idx_dir=str(tmp_path / "idx"), qs_offset=33, save_mm=True))
    files = sorted(p.name for p in out.iterdir())
    assert not [f for f in files if f.endswith(".sam")]
    assert {"x_sorted.bam", "x_sorted.bam.bai", "x_multimappers_sorted.bam",
            "x_multimappers_sorted.bam.bai"} <= set(files)
    assert res["bam"] == str(out / "x_sorted.bam")
    with pysam.AlignmentFile(res["bam"]) as b:
        assert b.header["HD"]["SO"] == "coordinate"
        assert any(pg["ID"] == "meRanGh" for pg in b.header["PG"])
