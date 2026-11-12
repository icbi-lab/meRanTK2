"""Command line interface of ``merantk util``."""

from __future__ import annotations

import argparse

from ..cli.options import _HelpFormatter
from .tools import refseq_gene_map, size_factors

DESCRIPTION = ("Helper tools: library size factors, RefSeq transcript to gene maps, calibration of the "
               "structure flag.")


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
    c = sub.add_parser("struct-calibrate", help="Calibrate the structure flag of annotate --structure with a "
                       "knockout vs wild type table of merantk joint.", formatter_class=_HelpFormatter)
    c.add_argument("-d", "--diff", required=True, help="merantk joint table diff_<A>_vs_<B>.tsv.")
    c.add_argument("--ko", required=True, help="Knockout group of the table (the other one is the wild type).")
    c.add_argument("--genome", required=True, help="Reference FASTA of the table (genome or transcripts).")
    c.add_argument("--temps", default="37,60,70", help="Folding temperatures (degC), comma separated.")
    c.add_argument("--structure", type=int, default=100, help="Bases folded on each side of the site.")
    c.add_argument("--struct-span", dest="span", type=int, default=100, help="Maximal base pair span.")
    c.add_argument("--min-rate", type=float, default=0.1,
                   help="Methylation rate of a methylated site (wild type for dependent, knockout for persistent).")
    c.add_argument("--max-sites", type=int, default=5000, help="Sites per class (random subset beyond).")
    c.add_argument("--exclude-motifs", default="CUCCA-overlap",
                   help="Motif classes not counted as persistent (other enzymes), comma separated.")
    c.add_argument("--motifs", default="", help="Motif classes (default: motifs.tsv of the package).")
    c.add_argument("-p", "--parallel", type=int, default=1, help="Worker processes.")
    c.add_argument("-o", "--out", required=True, help="Output prefix.")
    c.add_argument("--no-plots", action="store_true", help="Do not plot.")
    c.set_defaults(_run=_run_calib)


def _run_sf(args: argparse.Namespace) -> int:
    names = [x for x in args.names.split(",") if x]
    print("Library size factors estimation for:")
    for k, v in size_factors(args.count_file, names).items():
        print(f"{k}: {v:.4f}")
    return 0


def _run_calib(args: argparse.Namespace) -> int:
    from .struct_calibrate import calibrate, write

    res = calibrate(args.diff, args.ko, args.genome, [float(t) for t in args.temps.split(",") if t], w=args.structure,
                    span=args.span, min_rate=args.min_rate, max_sites=args.max_sites,
                    exclude=tuple(m for m in args.exclude_motifs.split(",") if m), motifs=args.motifs or None,
                    workers=max(args.parallel, 1))
    write(args.out, res, args.no_plots)
    return 0


def _run_map(args: argparse.Namespace) -> int:
    if args.map:
        with open(args.map, "w") as fh:
            refseq_gene_map(args.fasta, fh)
    else:
        refseq_gene_map(args.fasta)
    return 0
