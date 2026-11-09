"""Command line interface of ``merantk gh`` / legacy ``meRanGh``."""

from __future__ import annotations

import argparse
import os

from ..cli.options import Opt
from .cli_common import ALIGN_COMMON, GENOME_COMMON, add_runmodes, command_line, config_kwargs
from .genome import HISAT2_OPTS, GenomeConfig, align, mkbsidx_hisat2

DESCRIPTION = "Align RNA-BSseq reads to a genome (HISAT2)."

G_H = "hisat2"

IDX_OPTS = [
    Opt("fasta", ["--fasta"], ["fasta", "fa"], "Genome FASTA file(s) (comma separated or glob).", required=True),
    Opt("idx_dir", ["--index-dir"], ["bsidxdir", "id"], "Directory for the BS index.", required=True),
    Opt("threads", ["-t", "--threads"], ["threads", "t"], "Number of threads.", type=int, default=1),
    Opt("hisat2_build", ["--hisat2-build"], ["hisat2build", "hs2b"], "hisat2-build executable.",
        default="hisat2-build"),
]

ALIGN_OPTS = ALIGN_COMMON + GENOME_COMMON + [
    Opt("idx_dir", ["--index-dir"], ["bsidxdir", "id"], "meRanGh BS index directory.",
        default=os.environ.get("BS_HISAT2_IDX", ""), group=G_H),
    Opt("aligner_cmd", ["--hisat2"], ["hisat2cmd", "hisat2"], "hisat2 executable.", default="hisat2", group=G_H),
    Opt("gtf", ["--gtf"], ["GTF"], "GTF file with known splice sites.", default="", group=G_H),
    Opt("unmapped", ["--unmapped"], ["hisat2un", "un"], "Write unmapped reads.", action="store_true", group=G_H),
    Opt("max_edit_dist", ["-e", "--max-edit-dist"], ["max-edit-dist", "e"], "Maximum edit distance.",
        type=int, default=10, group=G_H),
    Opt("max_mm_rate", ["--max-mm-rate"], ["max-mm-rate", "mmr"], "Maximum mismatch rate.", type=float,
        default=0.05, group=G_H),
    Opt("_dbus", [], ["deleteBAMus", "dbus"], "", action="store_true"),
]


def _extra(p: argparse.ArgumentParser, legacy: bool) -> None:
    g = p.add_argument_group("HISAT2 pass-through options")
    g.add_argument("--hisat2-opt", dest="hisat2_opt", action="append", default=[], metavar="NAME[=VALUE]",
                   help="Additional hisat2 option, e.g. --hisat2-opt score-min=L,0,-0.2 (repeatable). "
                        f"Supported: {', '.join(sorted(HISAT2_OPTS))}")
    for name, typ in HISAT2_OPTS.items():
        flags = [f"--hisat2_{name}"] + ([f"-hisat2_{name}"] if legacy else [])
        if typ is None:
            g.add_argument(*flags, dest=f"ho_{name}", action="store_true", help=argparse.SUPPRESS)
        else:
            g.add_argument(*flags, dest=f"ho_{name}", type=typ, default=None, help=argparse.SUPPRESS)


def run_idx(args: argparse.Namespace) -> int:
    mkbsidx_hisat2(args.fasta, args.idx_dir, args.threads, args.hisat2_build)
    return 0


def run_align(args: argparse.Namespace) -> int:
    cfg = GenomeConfig(**config_kwargs(args, ALIGN_OPTS, GenomeConfig))
    cfg.aligner = "hisat2"
    opts: dict = {}
    for name in HISAT2_OPTS:
        v = getattr(args, f"ho_{name}", None)
        if v not in (None, False):
            opts[name] = v
    for s in args.hisat2_opt:
        k, _, v = s.partition("=")
        k = k.lstrip("-")
        if k not in HISAT2_OPTS:
            raise SystemExit(f"unsupported hisat2 option: {k}")
        opts[k] = v if v else (True if HISAT2_OPTS[k] is None else "")
    cfg.aligner_opts = opts
    cfg.command_line = command_line()
    align(cfg)
    return 0


def configure(parser: argparse.ArgumentParser, legacy: bool = False) -> None:
    add_runmodes(parser, legacy, IDX_OPTS, ALIGN_OPTS, run_idx, run_align, extra=_extra)
