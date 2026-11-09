"""Command line interface of ``merantk gs`` / legacy ``meRanGs``."""

from __future__ import annotations

import argparse
import os

from ..cli.options import Opt
from .cli_common import ALIGN_COMMON, GENOME_COMMON, add_runmodes, command_line, config_kwargs
from .genome import STAR_DEFAULTS, STAR_MULTI, STAR_RAM_DEFAULT, GenomeConfig, align, mkbsidx_star

DESCRIPTION = "Align RNA-BSseq reads to a genome (STAR)."

G_S = "STAR"
STAR_LEGACY = list(STAR_DEFAULTS) + ["limitGenomeGenerateRAM"]
# STAR options with a dedicated meRanGs option
STAR_MAPPED = {"sjdbGTFfile": "gtf", "sjdbOverhang": "sjdb_overhang",
               "sjdbGTFtagExonParentTranscript": "gtf_tag_ept", "sjdbGTFtagExonParentGene": "gtf_tag_epg",
               "runThreadN": "threads", "readFilesIn": None}

IDX_OPTS = [
    Opt("fasta", ["--fasta"], ["fasta", "fa"], "Genome FASTA file(s) (comma separated or glob).", required=True),
    Opt("idx_dir", ["--index-dir"], ["bsidxdir", "id"], "Directory for the BS index.", required=True),
    Opt("threads", ["-t", "--threads"], ["threads", "t"], "Number of threads.", type=int, default=1),
    Opt("star", ["--star"], ["starcmd", "star"], "STAR executable.", default="STAR"),
    Opt("gtf", ["--gtf"], ["GTF"], "GTF/GFF3 annotation for splice junctions.", default=""),
    Opt("gtf_tag_ept", ["--gtf-tag-ept"], ["GTFtagEPT"], "GTF tag: exon parent transcript.",
        default="transcript_id"),
    Opt("gtf_tag_epg", ["--gtf-tag-epg"], ["GTFtagEPG"], "GTF tag: exon parent gene.", default="gene_id"),
    Opt("sjdb_overhang", ["--sjdb-overhang"], ["sjO"], "sjdbOverhang (max read length - 1).", type=int,
        default=100),
    Opt("ram", ["--limit-genome-generate-ram"], ["star_limitGenomeGenerateRAM"],
        "STAR RAM limit (bytes) per index; the C2T and G2A indexes are built at the same time.",
        type=int, default=STAR_RAM_DEFAULT),
]

ALIGN_OPTS = ALIGN_COMMON + GENOME_COMMON + [
    Opt("idx_dir", ["--index-dir"], ["bsidxdir", "id"], "meRanGs BS index directory.",
        default=os.environ.get("BS_STAR_IDX", ""), group=G_S),
    Opt("idx_c2t", ["-x", "--index-c2t"], ["bsidxW", "x"], "STAR C2T index (default: <index-dir>/C2T).",
        default="", group=G_S),
    Opt("idx_g2a", ["-y", "--index-g2a"], ["bsidxC", "y"], "STAR G2A index (default: <index-dir>/G2A).",
        default="", group=G_S),
    Opt("aligner_cmd", ["--star"], ["starcmd", "star"], "STAR executable.", default="STAR", group=G_S),
    Opt("gtf", ["--gtf"], ["GTF", "star_sjdbGTFfile"], "GTF for on the fly junction insertion.", default="",
        group=G_S),
    Opt("gtf_tag_ept", ["--gtf-tag-ept"], ["GTFtagEPT", "star_sjdbGTFtagExonParentTranscript"],
        "GTF tag: exon parent transcript.", default="transcript_id", group=G_S),
    Opt("gtf_tag_epg", ["--gtf-tag-epg"], ["GTFtagEPG", "star_sjdbGTFtagExonParentGene"],
        "GTF tag: exon parent gene.", default="gene_id", group=G_S),
    Opt("sjdb_overhang", ["--sjdb-overhang"], ["sjO", "star_sjdbOverhang"], "sjdbOverhang.", type=int,
        default=100, group=G_S),
    Opt("unmapped", ["--unmapped"], ["starun", "un"], "Write unmapped reads.", action="store_true", group=G_S),
    Opt("dt_max_bases", ["--dovetail-max-bases"], ["dtMaxBases", "dtmb"], "Maximum protrusion of dovetailing "
        "mates.", type=int, default=20, group=G_S),
]


def _extra(p: argparse.ArgumentParser, legacy: bool) -> None:
    g = p.add_argument_group("STAR pass-through options")
    g.add_argument("--star-opt", dest="star_opt", action="append", default=[], metavar="NAME=VALUE",
                   help="Additional/overriding STAR option, e.g. --star-opt outFilterScoreMinOverLread=0.4 "
                        "(repeatable; multiple values separated by spaces)")
    for name in STAR_LEGACY:
        if name in STAR_MAPPED:
            continue
        flags = [f"--star_{name}"] + ([f"-star_{name}"] if legacy else [])
        g.add_argument(*flags, dest=f"so_{name}", nargs=STAR_MULTI.get(name, None), default=None,
                       help=argparse.SUPPRESS)
    if legacy:
        g.add_argument("--star_runThreadN", "-star_runThreadN", dest="threads", type=int, help=argparse.SUPPRESS)


def run_idx(args: argparse.Namespace) -> int:
    mkbsidx_star(args.fasta, args.idx_dir, args.threads, args.star, args.gtf, args.gtf_tag_ept,
                 args.gtf_tag_epg, args.sjdb_overhang, args.ram)
    return 0


def run_align(args: argparse.Namespace) -> int:
    cfg = GenomeConfig(**config_kwargs(args, ALIGN_OPTS, GenomeConfig))
    cfg.aligner = "star"
    opts: dict = {}
    for name in STAR_LEGACY:
        v = getattr(args, f"so_{name}", None)
        if v is not None:
            opts[name] = " ".join(v) if isinstance(v, list) else str(v)
    for s in args.star_opt:
        k, _, v = s.partition("=")
        opts[k.lstrip("-")] = v
    opts.pop("limitGenomeGenerateRAM", None)
    cfg.aligner_opts = opts
    cfg.command_line = command_line()
    align(cfg)
    return 0


def configure(parser: argparse.ArgumentParser, legacy: bool = False) -> None:
    add_runmodes(parser, legacy, IDX_OPTS, ALIGN_OPTS, run_idx, run_align, extra=_extra)
