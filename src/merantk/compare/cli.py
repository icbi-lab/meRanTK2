"""Command line interface of ``merantk compare`` / legacy ``meRanCompare``."""

from __future__ import annotations

import argparse

from ..cli.options import Opt
from .compare import CompareConfig, run_compare

DESCRIPTION = "Find differentially methylated (or Aza-IP enriched) sites between two conditions."


def _csv(s: str) -> list[str]:
    return [x for x in s.split(",") if x]


def _fcsv(s: str) -> list[float]:
    return [float(x) for x in _csv(s)]


OPTS = [
    Opt("files_a", ["-a", "--files-a"], ["condition-files-a", "fa"], "meRanCall result files of condition A "
        "(comma separated).", type=_csv, required=True),
    Opt("files_b", ["-b", "--files-b"], ["condition-files-b", "fb"], "meRanCall result files of condition B.",
        type=_csv, required=True),
    Opt("name_a", ["--name-a"], ["condition-name-a", "na"], "Name of condition A.", default="conditionA"),
    Opt("name_b", ["--name-b"], ["condition-name-b", "nb"], "Name of condition B.", default="conditionB"),
    Opt("size_factors_a", ["--size-factors-a"], ["size-factors-a", "sfa"], "Library size factors A.",
        type=_fcsv, default=[]),
    Opt("size_factors_b", ["--size-factors-b"], ["size-factors-b", "sfb"], "Library size factors B.",
        type=_fcsv, default=[]),
    Opt("min_rep", ["--min-rep"], ["minRep", "mr"], "Minimum number of replicates a site must be found in.",
        type=int, default=2),
    Opt("min_fc", ["--min-fc"], ["minFC", "fc"], "Minimum fold change.", type=float, default=None),
    Opt("sig", ["--sig"], ["sig", "s"], "p-value threshold.", type=float, default=0.01),
    Opt("fdr", ["--fdr"], ["fdr"], "FDR level.", type=float, default=0.05),
    Opt("counts_a", ["--counts-a"], [], "Counts tables of the samples of condition A (merantk call --sites "
        "<union> --counts-only), same order as -a: sites that were called in only one condition then get "
        "their real counts in the other (gained / uncovered) and are tested.", type=_csv, default=[]),
    Opt("counts_b", ["--counts-b"], [], "Counts tables of the samples of condition B.", type=_csv, default=[]),
    Opt("min_cov", ["--min-cov"], [], "Coverage that counts as 'covered' in a sample (site classes).",
        type=int, default=10),
    Opt("min_delta", ["--min-delta"], [], "Minimum difference of the methylation rates for a significant "
        "site in the complete table.", type=float, default=0.1),
    Opt("indep_filter", ["--no-indep-filter"], [], "Do not filter the tests on the coverage before the "
        "FDR (independent filtering).", action="store_false"),
    Opt("gtf", ["--gtf"], [], "GTF: add gene, biotype and region of the sites and plot the significant "
        "sites by biotype and region.", default=""),
    Opt("chr_prefix", ["--chr-prefix"], [], "Prefix added to the chromosome names of the calls (for --gtf).",
        default=""),
    Opt("chr_prefix_gff", ["--chr-prefix-gff"], [], "Prefix added to the chromosome names of the GTF.",
        default=""),
    Opt("no_plots", ["--no-plots"], [], "Do not plot.", action="store_true"),
    Opt("extended", ["--no-extended"], [], "Only write the meRanCompare files.", action="store_false"),
    Opt("aza", ["--aza"], ["azaMode", "aza"], "Aza-IP mode.", action="store_true"),
    Opt("out_dir", ["-o", "--out-dir"], [], "Output directory.", default="."),
]


def run(args: argparse.Namespace) -> int:
    cfg = CompareConfig(**{o.dest: getattr(args, o.dest) for o in OPTS})
    res = run_compare(cfg)
    for k, v in res["counts"].items():
        print(f"{k}: {v}")
    return 0
