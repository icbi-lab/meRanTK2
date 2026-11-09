"""Command line interface of ``merantk util``."""

from __future__ import annotations

import argparse

from ..cli.options import _HelpFormatter
from .tools import refseq_gene_map, size_factors

DESCRIPTION = "Helper tools: library size factors, RefSeq transcript to gene maps."


def configure(parser: argparse.ArgumentParser, legacy: bool = False) -> None:
    sub = parser.add_subparsers(dest="util", required=True, metavar="UTIL")
    p = sub.add_parser("size-factors", help="Estimate library size factors (median of ratios).",
                       formatter_class=_HelpFormatter)
    p.add_argument("-cf", "--count-file", dest="count_file", required=True,
                   help="Tab separated counts: feature<TAB>count1<TAB>count2...")
    p.add_argument("-cn", "--condition-names", dest="names", required=True,
                   help="Comma separated sample names (one per count column).")
    p.set_defaults(_run=_run_sf)
    q = sub.add_parser("refseq2gene", help="Create a transcript to gene map from a RefSeq FASTA file.",
                       formatter_class=_HelpFormatter)
    q.add_argument("-f", "--fasta", required=True, help="RefSeq RNA FASTA file.")
    q.add_argument("-m", "--map", default=None, help="Output map file (stdout if not given).")
    q.set_defaults(_run=_run_map)


def _run_sf(args: argparse.Namespace) -> int:
    names = [x for x in args.names.split(",") if x]
    print("Library size factors estimation for:")
    for k, v in size_factors(args.count_file, names).items():
        print(f"{k}: {v:.4f}")
    return 0


def _run_map(args: argparse.Namespace) -> int:
    if args.map:
        with open(args.map, "w") as fh:
            refseq_gene_map(args.fasta, fh)
    else:
        refseq_gene_map(args.fasta)
    return 0
