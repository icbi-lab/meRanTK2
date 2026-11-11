"""Command line interface of ``merantk t`` / legacy ``meRanT``."""

from __future__ import annotations

import argparse
import os

from ..cli.options import Opt
from .cli_common import ALIGN_COMMON, add_runmodes, command_line, config_kwargs
from .transcriptome import TConfig, align, mkbsidx, write_id2gene

DESCRIPTION = "Align RNA-BSseq reads to a transcriptome (Bowtie2)."

G_BT = "bowtie2"

IDX_OPTS = [
    Opt("fasta", ["--fasta"], ["fasta", "fa"], "Transcript FASTA file(s) (comma separated or glob).",
        required=True),
    Opt("idx_dir", ["--index-dir"], ["bsidxdir", "id"], "Directory for the BS index.", required=True),
    Opt("threads", ["-t", "--threads"], ["threads", "t"], "Number of threads.", type=int, default=1),
    Opt("bowtie2_build", ["--bowtie2-build"], ["bowtie2build", "bwt2b"], "bowtie2-build executable.",
        default="bowtie2-build"),
]

ALIGN_OPTS = ALIGN_COMMON + [
    Opt("index", ["-x", "--index"], ["bsidx", "x"], "Bowtie2 BS index (as printed by mkbsidx).",
        default=os.environ.get("BS_BWT2IDX", ""), group=G_BT),
    Opt("id2gene", ["--id2gene"], ["id2gene", "i2g"], "Transcript to gene map (id<TAB>gene<TAB>length).",
        default="", group=G_BT),
    Opt("bowtie2", ["--bowtie2"], ["bowtie2cmd", "bwt2"], "bowtie2 executable.", default="bowtie2", group=G_BT),
    Opt("mode", ["--mode"], ["bowtie2mode", "m"], "Alignment mode. end-to-end cannot soft-clip, so on reads of "
        "~100bp+ a read end mismatch (sequencing error, SNP, untrimmed adapter) rejects the whole read: local "
        "is the better default for current read lengths.", default="local",
        choices=["end-to-end", "local"], group=G_BT),
    Opt("N", ["-N"], ["bowtie2N", "N"], "bowtie2 -N", type=int, default=0, group=G_BT),
    Opt("L", ["-L"], ["bowtie2L", "L"], "bowtie2 -L", type=int, default=20, group=G_BT),
    Opt("D", ["-D"], ["bowtie2D", "D"], "bowtie2 -D", type=int, default=30, group=G_BT),
    Opt("R", ["-R"], ["bowtie2R", "R"], "bowtie2 -R", type=int, default=2, group=G_BT),
    Opt("I", ["-I"], ["bowtie2I", "I"], "bowtie2 -I (min insert)", type=int, default=0, group=G_BT),
    Opt("X", ["-X"], ["bowtie2X", "X"], "bowtie2 -X (max insert)", type=int, default=1000, group=G_BT),
    Opt("min_score", ["--min-score"], ["min-score"], "bowtie2 --min-score", default="", group=G_BT),
    Opt("k", ["-k"], ["bowtie2k", "k"], "bowtie2 -k", type=int, default=10, group=G_BT),
    Opt("all_alignments", ["-a", "--all"], ["bowtie2a", "a"], "bowtie2 -a (report all alignments)",
        action="store_true", group=G_BT),
    Opt("unmapped", ["--unmapped"], ["bowtie2un", "un"], "Write unmapped reads.", action="store_true",
        group=G_BT),
    Opt("report_ambiguous", ["--report-ambiguous"], ["reportAM", "ra"], "Report ambiguous alignments.",
        action="store_true", group=G_BT),
    Opt("max_edit_dist", ["-e", "--max-edit-dist"], ["max-edit-dist", "e"], "Maximum edit distance.",
        type=int, default=2, group=G_BT),
    Opt("max_mm_rate", ["--max-mm-rate"], ["max-mm-rate", "mmr"], "Maximum mismatch rate.", type=float,
        default=0.05, group=G_BT),
]

ID2GENE_OPTS = [
    Opt("gtf", ["--gtf"], [], "GTF annotation (the one the transcript FASTA was derived from).",
        required=True),
    Opt("out", ["-o", "--out"], [], "Output path for the map (id<TAB>gene<TAB>length).", required=True),
    Opt("gene_attribute", ["--gene-attribute"], [], "GTF attribute used as the gene column.",
        default="gene_id"),
]


def run_idx(args: argparse.Namespace) -> int:
    mkbsidx(args.fasta, args.idx_dir, args.threads, args.bowtie2_build)
    return 0


def run_align(args: argparse.Namespace) -> int:
    cfg = TConfig(**config_kwargs(args, ALIGN_OPTS, TConfig))
    cfg.command_line = command_line()
    align(cfg)
    return 0


def run_id2gene(args: argparse.Namespace) -> int:
    n, genes = write_id2gene(args.gtf, args.out, gene_attribute=args.gene_attribute)
    print(f"{n} transcripts, {genes} genes -> {args.out}")
    return 0


def configure(parser: argparse.ArgumentParser, legacy: bool = False) -> None:
    add_runmodes(parser, legacy, IDX_OPTS, ALIGN_OPTS, run_idx, run_align,
                 extra_modes=[("id2gene", "Write the transcript -> gene map from a GTF (no transcript "
                                          "FASTA needed).", ID2GENE_OPTS, run_id2gene)])
