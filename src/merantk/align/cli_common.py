"""Options shared by the aligner command line interfaces."""

from __future__ import annotations

import argparse
import os
import shlex
import sys
from typing import Any

from ..cli.options import COMMON, Opt, _HelpFormatter, add_options

G_IN = "input"
G_OUT = "output"
G_FILT = "filtering"
G_QC = "QC / m-bias"
G_RUN = "runtime"


def csv(s: str) -> list[str]:
    return [x for x in s.split(",") if x]


ALIGN_COMMON = [
    Opt("fastq_fwd", ["-f", "--fastq-fwd"], ["fastqF", "f"], "Forward (mate 1) FASTQ file(s), comma separated.",
        type=csv, default=[], group=G_IN),
    Opt("fastq_rev", ["-r", "--fastq-rev"], ["fastqR", "r"], "Reverse (mate 2) FASTQ file(s), comma separated.",
        type=csv, default=[], group=G_IN),
    Opt("first_n", ["--first"], ["first", "fn"], "Only process the first N reads of each file.", type=int,
        default=-1, group=G_IN),
    Opt("qs_offset", ["--qs-offset"], ["QSoffset", "qso"], "Quality score offset (33/64, default: detect).",
        type=int, default=None, group=G_IN),
    Opt("strandedness", ["--strandedness"], ["strandedness", "lib"],
        "Library strandedness, describing the -f (mate 1) reads: forward (from the RNA strand), reverse "
        "(complementary strand, e.g. dUTP/TruSeq stranded) or auto (inferred from the C/G content of "
        "the converted reads).", default="auto", choices=["auto", "forward", "reverse"], group=G_IN),
    Opt("illumina_qc", ["--illumina-qc"], ["illuminaQC", "iqc"], "Skip reads flagged by Illumina QC (:Y:).",
        action="store_true", group=G_FILT),
    Opt("force_dir", ["--force-dir"], ["forceDir", "fDir"],
        "Skip reads that look like they are not in the expected (bisulfite) direction.", action="store_true",
        group=G_FILT),
    Opt("out_dir", ["-o", "--out-dir"], ["outdir", "o"], "Output directory.", default="", group=G_OUT),
    Opt("sam", ["-S", "--sam"], ["sam", "S"], "Output base name; alignments are written to <name>_sorted.bam "
        "(a .sam/.bam suffix is removed).", default="", group=G_OUT),
    Opt("save_mm", ["--save-multimappers"], ["samMM", "MM"], "Write multi mappers to <name>_multimappers_sorted.bam "
        "instead of the main BAM.",
        action="store_true", group=G_OUT),
    Opt("omit_bam", ["--no-bam"], ["ommitBAM", "ob"], "Ignored (kept for compatibility): output is always a "
        "sorted, indexed BAM.",
        action="store_true", group=G_OUT),
    Opt("delete_sam", ["--delete-sam"], ["deleteSAM", "ds"], "Ignored (kept for compatibility): "
        "no SAM file is written.",
        action="store_true", group=G_OUT),
    Opt("unal_dir", ["--unal-dir"], ["unalDir", "ud"], "Directory for unmapped reads.", default="",
        group=G_OUT),
    Opt("mbias_plot", ["--mbias-plot"], ["mbiasplot", "mbp"], "Create m-bias plots.", action="store_true",
        group=G_QC),
    Opt("mbias_qs", ["--mbias-qs"], ["mbiasQS", "mbQS"], "Quality threshold for the HQ m-bias line.",
        type=int, default=30, group=G_QC),
    Opt("no_plots", ["--no-plots"], [], "Do not plot the alignment statistics (<name>_stats.png).",
        action="store_true", group=G_QC),
    Opt("fix_mate_overlap", ["--fix-mate-overlap"], ["fixMateOverlap", "fmo"],
        "Remove the overlapping part of read mates.", action="store_true", group=G_FILT),
    Opt("hard_clip_mo", ["--hard-clip-overlap"], ["hardClipMO", "hcmo"],
        "Hard (instead of soft) clip the mate overlap.", action="store_true", group=G_FILT),
    Opt("threads", ["-t", "--threads"], ["threads", "t"], "Number of threads.", type=int, default=1,
        group=G_RUN),
    Opt("workers", ["--workers"], [], "Alignment post-processing worker processes (0: automatic).", type=int,
        default=0, group=G_RUN),
    Opt("tmp_dir", ["--tmp-dir"], ["tmpdir", "tmp"], "Directory for temporary files.", default="",
        group=G_RUN),
]

GENOME_COMMON = [
    Opt("make_bg", ["--bedgraph"], ["mkbg", "bg"], "Create a bedGraph coverage file.", action="store_true",
        group=G_OUT),
    Opt("min_bg_cov", ["--min-bg-cov"], ["minbgCov", "mbgc"], "Minimum coverage reported in the bedGraph.",
        type=int, default=1, group=G_OUT),
    Opt("bg_scale", ["--bg-scale"], ["bgScale", "bgs"], "bedGraph scaling (log2, log10).", default="",
        choices=["", "log2", "log10"], group=G_OUT),
    Opt("dovetail", ["--dovetail"], ["dovetail", "dt"], "Allow dovetailing mates.", action="store_true",
        group=G_FILT),
]


def config_kwargs(args: argparse.Namespace, opts: list[Opt], cls: Any) -> dict:
    fields = set(cls.__dataclass_fields__)
    kw = {o.dest: getattr(args, o.dest) for o in opts if o.dest in fields and hasattr(args, o.dest)}
    return kw


def add_runmodes(parser: argparse.ArgumentParser, legacy: bool, idx_opts: list[Opt], align_opts: list[Opt],
                 run_idx, run_align, extra=None, extra_modes: list[tuple[str, str, list[Opt], Any]] | None = None
                 ) -> None:
    """``extra_modes``: additional (name, help, opts, run_fn) runmodes beyond mkbsidx/align, e.g.
    meRanT's ``id2gene``."""
    sub = parser.add_subparsers(dest="runmode", required=True, metavar="RUNMODE")
    p1 = sub.add_parser("mkbsidx", help="Build the bisulfite index.", formatter_class=_HelpFormatter,
                        allow_abbrev=False)
    add_options(p1, idx_opts + COMMON, legacy=legacy)
    p1.set_defaults(_run=run_idx)
    p2 = sub.add_parser("align", help="Align bisulfite reads.", formatter_class=_HelpFormatter,
                        allow_abbrev=False)
    add_options(p2, align_opts + COMMON, legacy=legacy)
    if extra:
        extra(p2, legacy)
    p2.set_defaults(_run=run_align)
    for name, help_, opts, run_fn in extra_modes or []:
        p = sub.add_parser(name, help=help_, formatter_class=_HelpFormatter, allow_abbrev=False)
        add_options(p, opts + COMMON, legacy=legacy)
        p.set_defaults(_run=run_fn)


def command_line() -> str:
    return " ".join(shlex.quote(a) for a in [os.path.basename(sys.argv[0]), *sys.argv[1:]])
