"""Command line interface of ``merantk annotate`` / legacy ``meRanAnnotate``."""

from __future__ import annotations

import argparse

from ..cli.options import Opt
from .annotate import AnnotateConfig, run_annotate

DESCRIPTION = "Annotate m5C sites (meRanCall/meRanCompare results) or BED regions with GFF3/GTF features."

OPTS = [
    Opt("tab", ["-t", "--tab"], ["tab", "t"], "meRanCall/meRanCompare result file.", default=None),
    Opt("bed", ["-b", "--bed"], ["BED", "b"], "BED file.", default=None),
    Opt("gff", ["-g", "--gff"], ["gff", "g"], "GFF3 (or GTF with --gtf) annotation.", required=True),
    Opt("gtf", ["--gtf"], ["ensGTF", "gtf"], "The annotation is a GTF (Ensembl/GENCODE) file.",
        action="store_true"),
    Opt("features", ["-f", "--feature"], ["feature", "f"], "Features to report, separated by '|' "
        "(default GFF3: gene|mRNA|transcript|ncRNA, GTF: gene|transcript).", default=""),
    Opt("expand", ["--expand"], ["expandResults", "er"], "One output line per overlapping feature.",
        action="store_true"),
    Opt("out", ["-o", "--out"], ["outfile", "o"], "Output file (stdout if not given).", default=None),
    Opt("chr_prefix", ["--chr-prefix"], ["chrPrefix", "cp"], "Prefix added to input chromosome names.",
        default=""),
    Opt("chr_prefix_gff", ["--chr-prefix-gff"], ["chrPrefixG", "cpg"], "Prefix added to annotation "
        "chromosome names.", default=""),
    Opt("report_dist", ["--report-dist"], ["reportDist", "rd"], "Report distances to feature ends "
        "(implies --expand).", action="store_true"),
    Opt("relative_dist", ["--relative-dist"], ["relativeDist", "reld"], "Report distances relative to the "
        "feature length (%%).", action="store_true"),
    Opt("classify", ["--classify"], [], "Classify the sites of a table (--tab, with --gtf): gene, biotype, region "
        "(CDS, 5'UTR, 3'UTR, ncRNA_exon, intron, intergenic), position along the mRNA and motif class; "
        "columns are appended.", action="store_true"),
    Opt("motifs", ["--motifs"], [], "Motif classes (name<TAB>regex, see motifs.tsv of the package).", default=""),
    Opt("snp_vcf", ["--snp-vcf"], [], "Indexed VCF/BCF: flag sites overlapping a SNV (--classify).", default=""),
    Opt("known_sites", ["--known-sites"], [], "BED of known m5C sites: flag overlapping sites (--classify).",
        default=""),
    Opt("structure", ["--structure"], [], "Fold +-W bases around every site (genome sequence on the RNA strand, "
        "ViennaRNA) and report whether the site is paired and its pairing probability (--classify, --genome). "
        "Sites in stems can be unconverted Cs.", type=int, default=0),
    Opt("genome", ["--genome"], [], "Genome FASTA for --structure.", default=""),
    Opt("summary", ["--summary"], [], "Write <PREFIX>_annot_stats.tsv, _annot_hist.tsv and _annot_stats.png "
        "(--classify).", default=""),
    Opt("logo_flank", ["--logo-flank"], [], "Bases around the site in the sequence logo (from seqContext, or "
        "from --genome if the context is shorter).", type=int, default=5),
    Opt("no_plots", ["--no-plots"], [], "Do not plot the --summary.", action="store_true"),
    Opt("_parallel", [], ["parallel", "p"], "", type=int, default=1),
]


def run(args: argparse.Namespace) -> int:
    kw = {o.dest: getattr(args, o.dest) for o in OPTS if not o.dest.startswith("_")}
    run_annotate(AnnotateConfig(**kw))
    return 0
