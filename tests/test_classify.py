import os

import pysam

from merantk.annotate.annotate import AnnotateConfig, run_annotate
from merantk.annotate.classify import KnownSites, motif_class, read_gene_model, read_motifs

GTF = "\n".join("\t".join(f) for f in [
    # gene A (+): exons 1000-1199, 1500-2000; CDS 1100-1199, 1500-1799 -> 5'UTR 100, CDS 400, 3'UTR 201 nt
    ["chr1", "t", "gene", "1000", "2000", ".", "+", ".", 'gene_id "A"; gene_name "GA"; gene_type "protein_coding";'],
    ["chr1", "t", "exon", "1000", "1199", ".", "+", ".", 'gene_id "A"; transcript_id "tA";'],
    ["chr1", "t", "exon", "1500", "2000", ".", "+", ".", 'gene_id "A"; transcript_id "tA";'],
    ["chr1", "t", "CDS", "1100", "1199", ".", "+", ".", 'gene_id "A"; transcript_id "tA";'],
    ["chr1", "t", "CDS", "1500", "1799", ".", "+", ".", 'gene_id "A"; transcript_id "tA";'],
    # gene B (-): non-coding, single exon
    ["chr1", "t", "gene", "3000", "3500", ".", "-", ".", 'gene_id "B"; gene_name "GB"; gene_type "lncRNA";'],
    ["chr1", "t", "exon", "3000", "3500", ".", "-", ".", 'gene_id "B"; transcript_id "tB";'],
    # gene C (-): exon 5000-5299, CDS 5050-5249 -> 5'UTR 5250-5299 (50 nt), CDS 200, 3'UTR 5000-5049
    ["chr1", "t", "gene", "5000", "5299", ".", "-", ".", 'gene_id "C"; gene_name "GC"; gene_type "protein_coding";'],
    ["chr1", "t", "exon", "5000", "5299", ".", "-", ".", 'gene_id "C"; transcript_id "tC";'],
    ["chr1", "t", "CDS", "5050", "5249", ".", "-", ".", 'gene_id "C"; transcript_id "tC";'],
]) + "\n"


def test_regions_and_metagene(tmp_path):
    g = tmp_path / "g.gtf"
    g.write_text(GTF)
    m = read_gene_model(str(g))
    r = m.classify("chr1", 1050, "+")
    assert r[:4] == ("A", "GA", "protein_coding", "5'UTR") and abs(r[4] - 0.5) < 1e-9
    r = m.classify("chr1", 1150, "+")
    assert r[3] == "CDS" and abs(r[4] - (1 + 50 / 400)) < 1e-9
    assert m.classify("chr1", 1300, "+")[3] == "intron" and m.classify("chr1", 1300, "+")[4] is None
    r = m.classify("chr1", 1900, "+")
    assert r[3] == "3'UTR" and abs(r[4] - (2 + 100 / 201)) < 1e-9
    assert m.classify("chr1", 3100, "-")[3:] == ("ncRNA_exon", None)
    assert m.classify("chr1", 3100, "+")[3] == "intergenic"  # the gene is on the other strand
    assert m.classify("chr1", 3100, ".")[3] == "ncRNA_exon"
    r = m.classify("chr1", 5280, "-")  # minus strand: the 5'UTR has the high coordinates
    assert r[3] == "5'UTR" and abs(r[4] - 19 / 50) < 1e-9
    assert m.classify("chr1", 5010, "-")[3] == "3'UTR"
    assert m.classify("chr2", 5, "+")[3] == "intergenic"


def test_id2gene_from_gtf_alone(tmp_path):
    """merantk t id2gene: the transcript -> gene map, with no transcript FASTA involved at all -- the
    gene and the spliced transcript length both come from the GTF's own exon structure."""
    from merantk.align.transcriptome import write_id2gene

    g = tmp_path / "g.gtf"
    g.write_text(GTF)
    out = tmp_path / "id2gene.txt"
    n, genes = write_id2gene(str(g), str(out))  # default gene_attribute="gene_id"
    assert (n, genes) == (3, 3)
    rows = {r[0]: (r[1], int(r[2])) for r in (ln.split("\t") for ln in out.read_text().splitlines())}
    assert rows == {"tA": ("A", 701), "tB": ("B", 501), "tC": ("C", 300)}

    # --gene-attribute gene_name: the gene column is the symbol instead of the stable id
    out2 = tmp_path / "id2gene_symbols.txt"
    write_id2gene(str(g), str(out2), gene_attribute="gene_name")
    rows2 = {r[0]: r[1] for r in (ln.split("\t") for ln in out2.read_text().splitlines())}
    assert rows2 == {"tA": "GA", "tB": "GB", "tC": "GC"}


def test_transcript_coordinates(tmp_path):
    """Sites in transcript coordinates (meRanT): the contig is the transcript id, positions run 5' to 3'."""
    g = tmp_path / "g.gtf"
    g.write_text(GTF)
    m = read_gene_model(str(g))
    assert m.classify("tA", 50, "+")[:4] == ("A", "GA", "protein_coding", "5'UTR")
    assert m.classify("tA", 101, "+")[3] == "CDS"
    assert m.classify("tA", 600, "+")[3] == "3'UTR"
    assert m.classify("tB", 10, "+")[:4] == ("B", "GB", "lncRNA", "ncRNA_exon")
    assert m.classify("tC", 10, "+")[3] == "5'UTR"  # minus strand gene: transcript coordinates are 5' to 3'
    assert m.classify("tC", 280, "+")[3] == "3'UTR"
    assert m.classify("tA", 50, "-")[2:4] == ("protein_coding", "antisense")
    assert m.classify("tX", 50, "+")[3] == "intergenic"


def test_motif_classes():
    motifs = read_motifs()
    assert motif_class("aaCtccaa", motifs) == "CUCCA-overlap"  # site = first C of CTCCA
    assert motif_class("ctCcaaaa", motifs) == "CUCCA-overlap"  # second C
    assert motif_class("ctcCaaaa", motifs) == "CUCCA-overlap"  # last C
    assert motif_class("aaagCaaa", motifs) == "other"
    assert motif_class("C", motifs) == "other"


def test_known_sites(tmp_path):
    b = tmp_path / "k.bed"
    b.write_text("chr1\t1049\t1050\tk1\t0\t+\nchr1\t1999\t2000\tk2\t0\t-\n")
    k = KnownSites(str(b))
    assert k.overlaps("chr1", 1050, "+") and not k.overlaps("chr1", 1050, "-")
    assert k.overlaps("chr1", 2000, "-") and not k.overlaps("chr1", 1051, "+")


def test_classify_table(tmp_path):
    g = tmp_path / "g.gtf"
    g.write_text(GTF)
    tab = tmp_path / "calls.txt"
    tab.write_text("#SeqID\trefPos\trefStrand\tseqContext\n"
                   "chr1\t1050\t+\taaCtccaa\nchr1\t1150\t+\tgcgtCgatc\nchr1\t1900\t+\taaaaCaaaa\nchr1\t3100\t-\tcccCggg\n"
                   "chr1\t9000\t+\ttttCttt\n")
    vcf = tmp_path / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t1150\t.\tC\tT\t.\t.\t.\nchr1\t1900\t.\tCA\tC\t.\t.\t.\n")
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    bed = tmp_path / "k.bed"
    bed.write_text("chr1\t1049\t1050\tk1\t0\t+\n")
    out = str(tmp_path / "annot.txt")
    prefix = str(tmp_path / "sum")
    n = run_annotate(AnnotateConfig(gff=str(g), gtf=True, tab=str(tab), classify=True, out=out, summary=prefix,
                                    snp_vcf=str(vcf) + ".gz", known_sites=str(bed)))
    assert n == 5
    rows = [ln.rstrip("\n").split("\t") for ln in open(out)]
    hdr = rows[0][0:1] + rows[0][1:]
    assert hdr[-8:] == ["gene_id", "gene_name", "gene_type", "region", "metagene", "motif", "known_site", "snp"]
    d = [dict(zip([h.lstrip("#") for h in rows[0]], r, strict=True)) for r in rows[1:]]
    assert [x["region"] for x in d] == ["5'UTR", "CDS", "3'UTR", "ncRNA_exon", "intergenic"]
    assert d[0]["motif"] == "CUCCA-overlap" and d[0]["known_site"] == "1" and d[0]["snp"] == "0"
    assert d[1]["snp"] == "1" and d[2]["snp"] == "0"  # an indel is no SNV
    stats = {r.split("\t")[1]: r.split("\t")[2] for r in open(prefix + "_annot_stats.tsv").read().splitlines()[1:]}
    assert stats["sites"] == "5" and stats["CDS"] == "1" and stats["intergenic"] == "1"
    assert stats["sites overlapping a SNP"] == "1"
    assert os.path.getsize(prefix + "_annot_stats.png") > 0
    hist = [ln.split("\t") for ln in open(prefix + "_annot_hist.tsv").read().splitlines()[1:]]
    assert sum(int(y) for h, _, y in hist if h == "region") == 5


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _structure_genome(tmp_path):
    """chr1: a stable GC hairpin, a weak AU hairpin and a single-stranded C, in poly-A; chr2 = reverse complement."""
    a = "A" * 70  # longer than the folding window: the elements do not pair with each other
    stable = a + "GGGCGCGGAC" + "GAAA" + _rc("GGGCGCGGAC") + a
    weak = a + "CATTG" + "AAAAA" + _rc("CATTG") + a
    single = a + "C" + a
    seq = stable + weak + single
    fa = str(tmp_path / "g.fa")
    from conftest import write_fasta

    write_fasta(fa, {"chr1": seq, "chr2": _rc(seq)})
    k = len(a)
    sites = {"stable": k + 3 + 1, "weak": len(stable) + k + 1, "single": len(stable) + len(weak) + k + 1}
    return fa, len(seq), sites


def test_structure_unpaired(tmp_path, monkeypatch):
    import pytest

    pytest.importorskip("RNA")
    from merantk.annotate.structure import StructParams, site_unpaired

    fa, n, at = _structure_genome(tmp_path)
    sites = [("chr1", at["stable"], "+"), ("chr1", at["weak"], "+"), ("chr1", at["single"], "+"),
             ("chr2", n + 1 - at["stable"], "-"), ("chrX", 5, "+")]
    hot = site_unpaired(sites, fa, StructParams(w=60, span=60, temp=60))
    cold = site_unpaired(sites, fa, StructParams(w=60, span=60, temp=37))
    assert hot[0] < 0.05 and cold[0] < 0.05  # a stable stem persists at the bisulfite temperature
    assert cold[1] < 0.2 < hot[1]  # a weak stem melts
    assert hot[2] > 0.9 and cold[2] > 0.9
    assert hot[3] == pytest.approx(hot[0], abs=1e-9)  # minus strand = the RNA of the reverse complement
    assert hot[4] is None  # contig not in the FASTA
    # a stem spanning more than the window it is folded in is not split (RNAplfold would count it unpaired)
    import merantk.annotate.structure as S

    long = "A" * 120 + "GGCGCGC" + "AT" * 30 + "GCGCGCC" + "A" * 120
    from conftest import write_fasta

    write_fasta(str(tmp_path / "l.fa"), {"l": long})
    assert site_unpaired([("l", 123, "+")], str(tmp_path / "l.fa"), StructParams(w=100, temp=60))[0] < 0.05
    # workers (several batches) do not change the values
    monkeypatch.setattr(S, "BATCH", 2)
    assert site_unpaired(sites, fa, StructParams(w=60, span=60, temp=60), workers=2) == pytest.approx(hot)


def test_structure_unindexed_fasta(tmp_path, monkeypatch):
    import shutil

    import pytest

    pytest.importorskip("RNA")
    import merantk.annotate.structure as S

    fa, n, at = _structure_genome(tmp_path)
    plain = str(tmp_path / "plain.fa")
    shutil.copy(fa, plain)  # no .fai: it is written once, before the workers open the FASTA
    monkeypatch.setattr(S, "BATCH", 1)
    sites = [("chr1", at["stable"], "+"), ("chr1", at["single"], "+"), ("chr2", n + 1 - at["stable"], "-")]
    vals = S.site_unpaired(sites, plain, S.StructParams(w=60, span=60, temp=60), workers=2)
    assert os.path.exists(plain + ".fai") and None not in vals


def test_structure_flag(tmp_path):
    import pytest

    pytest.importorskip("RNA")
    fa, n, at = _structure_genome(tmp_path)
    tab = tmp_path / "calls.txt"
    tab.write_text(f"#SeqID\trefPos\trefStrand\nchr1\t{at['stable']}\t+\nchr1\t{at['single']}\t+\n"
                   f"chr2\t{n + 1 - at['weak']}\t-\n")
    # alone: no annotation file
    out = str(tmp_path / "s.txt")
    assert run_annotate(AnnotateConfig(tab=str(tab), out=out, structure=60, genome=fa)) == 3
    rows = [ln.rstrip("\n").split("\t") for ln in open(out)]
    assert rows[0][-2:] == ["struct_unpaired", "struct_flag"]
    assert [r[-1] for r in rows[1:]] == ["1", "0", "0"]
    prefix = str(tmp_path / "alone")
    res = run_annotate(AnnotateConfig(tab=str(tab), out=out, structure=60, genome=fa, summary=prefix))
    stats = {r.split("\t")[1]: r.split("\t")[2] for r in open(prefix + "_annot_stats.tsv").read().splitlines()[1:]}
    assert stats["sites folded"] == "3" and stats["in a stable structure (struct_flag)"] == "1"
    assert os.path.getsize(prefix + "_annot_stats.png") > 0
    with pytest.raises(ValueError, match="--genome"):
        run_annotate(AnnotateConfig(tab=str(tab), out=out, structure=60))
    # with --classify
    g = tmp_path / "g.gtf"
    g.write_text('chr1\tt\tgene\t1\t%d\t.\t+\t.\tgene_id "A"; gene_name "GA"; gene_type "lncRNA";\n' % n)
    out = str(tmp_path / "o.txt")
    from merantk.annotate.classify import classify_table

    res = classify_table(AnnotateConfig(gff=str(g), gtf=True, tab=str(tab), classify=True, out=out, structure=60,
                                        genome=fa, struct_temp=37, summary=str(tmp_path / "s")))
    rows = [ln.rstrip("\n").split("\t") for ln in open(out)]
    assert rows[0][-2:] == ["struct_unpaired", "struct_flag"]
    assert [r[-1] for r in rows[1:]] == ["1", "0", "1"]  # at 37 degC the weak stem counts
    assert (res["structure"].flagged, res["structure"].folded) == (2, 3)
    # logo and motif classes without the flagged sites: 1 of the 3 sites is not flagged
    pfm = [ln.split("\t") for ln in open(str(tmp_path / "s") + "_logo_unflagged_pfm.tsv").read().splitlines()[1:]]
    assert [int(r[5]) for r in pfm] == [1] * 11 and pfm[5][2] == "1"  # n per position, the site base is C
    assert sum(res["motifs_unflagged"].values()) == 1 and sum(res["motifs"].values()) == 3
    assert os.path.getsize(str(tmp_path / "s") + "_logo_unflagged.png") > 0
    hist = [ln.split("\t") for ln in open(str(tmp_path / "s") + "_annot_hist.tsv").read().splitlines()[1:]]
    assert sum(int(y) for h, _, y in hist if h == "struct_unpaired") == 3
    assert [r[1:] for r in hist if r[0] == "struct_flag_biotype"] == [["lncRNA", "50.0"], ["intergenic", "100.0"]]


def test_logo_density_biotype(tmp_path):
    import numpy as np
    import pytest
    from conftest import write_fasta

    from merantk.annotate.classify import metagene_density, read_context
    from merantk.core import logo as L

    assert read_context("aaaaaCgggggt", 5) == "AAAAACGGGGG" and read_context("aaCtt", 5) is None
    # information content: a fixed base, with the small-sample correction e(n)
    cnt = np.array([[0, 100, 0, 0], [25, 25, 25, 25], [0, 0, 0, 0]])
    ic = L.information(cnt)
    assert ic[0] == pytest.approx(2 - 3 / (2 * np.log(2) * 100)) and ic[1] == pytest.approx(0, abs=0.05) and ic[2] == 0
    # density: integrates to 1 over [0, 3], peak where the sites are, no drop at the ends (reflection)
    rng = np.random.default_rng(0)
    x, d = metagene_density(list(rng.uniform(0, 0.2, 400)) + list(rng.uniform(2.8, 3.0, 400)))
    assert (d * 3 / len(d)).sum() == pytest.approx(1.0, abs=0.01) and d[0] > d[len(d) // 2] * 5
    assert d[0] > 0.6 and d[-1] > 0.6 and metagene_density([1.0]) is None

    # sites on a genome with a CUCCA-like C context; the short seqContext is completed from the genome
    seq = "".join(rng.choice(list("ACGT"), 400))
    sites = [60, 120, 180, 240]
    seq = list(seq)
    for p in sites:
        seq[p - 1] = "C"
        seq[p] = "T"  # the base after the site: T -> shows as U at +1
    seq = "".join(seq)
    fa = str(tmp_path / "g.fa")
    write_fasta(fa, {"chr1": seq})
    g = tmp_path / "g.gtf"
    g.write_text('chr1\tt\tgene\t1\t200\t.\t+\t.\tgene_id "A"; gene_name "GA"; gene_type "protein_coding";\n'
                 'chr1\tt\texon\t1\t200\t.\t+\t.\tgene_id "A"; transcript_id "TA";\n'
                 'chr1\tt\tCDS\t50\t150\t.\t+\t.\tgene_id "A"; transcript_id "TA";\n'
                 'chr1\tt\tgene\t201\t400\t.\t+\t.\tgene_id "B"; gene_name "GB"; gene_type "lncRNA";\n'
                 'chr1\tt\texon\t201\t400\t.\t+\t.\tgene_id "B"; transcript_id "TB";\n')
    tab = tmp_path / "calls.txt"
    tab.write_text("#SeqID\trefPos\trefStrand\tseqContext\n" + "".join(f"chr1\t{p}\t+\taaCtt\n" for p in sites))
    prefix = str(tmp_path / "s")
    res = run_annotate(AnnotateConfig(gff=str(g), gtf=True, tab=str(tab), classify=True, out=str(tmp_path / "o.txt"),
                                      summary=prefix, genome=fa, logo_flank=5))
    assert res == 4
    pfm = [ln.split("\t") for ln in open(prefix + "_logo_pfm.tsv").read().splitlines()[1:]]
    assert len(pfm) == 11 and pfm[5][2] == "4" and pfm[6][4] == "4"  # C at 0 and T (U) at +1 in all 4 sites
    assert os.path.getsize(prefix + "_logo.png") > 0 and os.path.getsize(prefix + "_annot_stats.png") > 0
    stats = [r.split("\t") for r in open(prefix + "_annot_stats.tsv").read().splitlines()[1:]]
    flat = {r[1]: r[2] for r in stats if len(r) > 2}
    assert flat["protein_coding sites"] == "3" and flat["lncRNA sites"] == "1" and flat["lncRNA genes"] == "1"
    hist = [ln.split("\t") for ln in open(prefix + "_annot_hist.tsv").read().splitlines()[1:]]
    assert {h for h, _, _ in hist} >= {"biotype", "metagene", "logo_A", "logo_U"}
    assert dict((x, int(y)) for h, x, y in hist if h == "biotype") == {"protein_coding": 3, "lncRNA": 1}


def test_structure_controls(tmp_path):
    import random

    import pysam
    import pytest
    from conftest import write_fasta

    from merantk.annotate.structure import StructSummary, control_sites

    random.seed(3)
    seq = "".join(random.choice("ACGT") for _ in range(3000))
    fa = str(tmp_path / "r.fa")
    write_fasta(fa, {"r": seq})
    f = pysam.FastaFile(fa)
    rc = str.maketrans("ACGT", "TGCA")
    for strand in "+-":
        # a C of the RNA, away from the ends, whose 3' bases are e.g. GG on the RNA
        rna = seq if strand == "+" else seq.translate(rc)[::-1]
        j = next(i for i in range(1000, 2000) if rna[i] == "C")
        pos = j + 1 if strand == "+" else len(seq) - j
        called = {("r", pos, strand)}
        ctrl = control_sites(f, ("r", pos, strand), 5, 300, called)
        assert ctrl == control_sites(f, ("r", pos, strand), 5, 300, called)  # reproducible
        assert len(ctrl) == 5 and ("r", pos, strand) not in ctrl
        for _, p, s in ctrl:
            assert s == strand and abs(p - pos) <= 300
            k = p - 1 if strand == "+" else len(seq) - p
            assert rna[k] == "C" and rna[k + 1:k + 3] == rna[j + 1:j + 3]  # same 3' context
    assert control_sites(f, ("x", 5, "+"), 5, 300, set()) == []
    # enrichment: sites like their controls -> about 1; all sites flagged, a third of the controls -> 3
    assert StructSummary.enrichment(30, 100, 150, 500)[0] == pytest.approx(1.0)
    e = StructSummary.enrichment(100, 100, 100, 300)
    assert e[0] == pytest.approx(3.0) and e[1] < 3 < e[2]
    assert StructSummary.enrichment(0, 100, 10, 100) is None


def test_structure_background_summary(tmp_path):
    import pytest

    pytest.importorskip("RNA")
    fa, n, at = _structure_genome(tmp_path)
    tab = tmp_path / "calls.txt"
    tab.write_text(f"#SeqID\trefPos\trefStrand\nchr1\t{at['stable']}\t+\nchr1\t{at['single']}\t+\n")
    prefix = str(tmp_path / "bg")
    res = run_annotate(AnnotateConfig(tab=str(tab), out=str(tmp_path / "o.txt"), structure=60, genome=fa,
                                      struct_background=3, struct_bg_window=200, summary=prefix))
    assert res == 2
    stats = {r.split("\t")[1]: r.split("\t")[2] for r in open(prefix + "_annot_stats.tsv").read().splitlines()[1:]}
    assert int(stats["control Cs folded"]) > 0
    hist = [ln.split("\t")[0] for ln in open(prefix + "_annot_hist.tsv").read().splitlines()[1:]]
    assert "struct_unpaired_bg" in hist
