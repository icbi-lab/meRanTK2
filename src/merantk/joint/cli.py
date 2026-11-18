"""Command line interface of ``merantk joint``."""

from __future__ import annotations

import argparse

from ..cli.options import Opt
from .joint import JointConfig, run_joint

DESCRIPTION = ("Joint analysis of replicates: consensus calls per group and differential methylation "
               "(beta-binomial) between groups, from the counts of 'merantk call --counts-only'.")


def _contrast(s: str) -> list[tuple[str, str]]:
    out = []
    for part in s.split(","):
        a, sep, b = part.partition(":")
        if not sep or not a or not b:
            raise argparse.ArgumentTypeError(f"contrast '{part}': use GROUPA:GROUPB (comma separated)")
        out.append((a, b))
    return out


OPTS = [
    Opt("design", ["-d", "--design"], [], "Design table (header sample, group, counts; tab or comma separated): "
        "the counts file (merantk call --counts-only) of every sample; paths relative to the table.",
        required=True),
    Opt("out_dir", ["-o", "--out-dir"], [], "Output directory.", default="."),
    Opt("contrasts", ["--contrast"], [], "Comparisons GROUPA:GROUPB (comma separated); default: all pairs of "
        "groups. The difference is reported as A minus B.", type=_contrast, default=[]),
    Opt("min_cov", ["--min-cov"], [], "Consensus: minimum pooled coverage of a group.", type=int, default=20),
    Opt("min_c", ["--min-c"], [], "Consensus: minimum pooled number of Cs.", type=int, default=3),
    Opt("min_meth_rate", ["--min-meth-rate"], [], "Consensus: minimum methylation rate.", type=float, default=0.1),
    Opt("min_cov_rep", ["--min-cov-rep"], [], "A replicate supports a site with at least this coverage ...",
        type=int, default=5),
    Opt("min_meth_rate_rep", ["--min-meth-rate-rep"], [], "... and at least this methylation rate.", type=float,
        default=0.05),
    Opt("min_rep", ["--min-rep"], [], "Consensus: supporting replicates required (at most the group size).",
        type=int, default=2),
    Opt("fdr", ["--fdr"], [], "Consensus: FDR level.", type=float, default=0.05),
    Opt("non_c_ref", ["--non-c-ref"], [], "Consensus: also call sites whose reference base on the site's strand "
        "is not a C (call state MV, e.g. a reference T read as C). Default: only reference Cs are tested; an "
        "unconverted C at another base is a variant or a sequencing error, not evidence of m5C.",
        action="store_true"),
    Opt("default_nonconv", ["--default-nonconv"], [], "Non-conversion rate where the counts have no conversion "
        "rate.", type=float, default=0.01),
    Opt("min_cov_group", ["--min-cov-group"], [], "Differential: minimum pooled coverage in both groups.",
        type=int, default=10),
    Opt("diff_fdr", ["--diff-fdr"], [], "Differential: FDR level.", type=float, default=0.05),
    Opt("min_diff", ["--min-diff"], [], "Differential: minimum absolute difference of the methylation rates "
        "for 'significant'.", type=float, default=0.1),
    Opt("independent_filtering", ["--no-independent-filtering"], [], "Switch off the independent filtering "
        "on the coverage.", action="store_false"),
    Opt("gtf", ["--gtf"], [], "Annotation (GTF/GFF3): report gene symbols instead of gene ids and label the "
        "plots with them.", default=""),
    Opt("chr_prefix_gff", ["--chr-prefix-gff"], [], "Prefix added to the annotation chromosome names.",
        default=""),
    Opt("no_plots", ["--no-plots"], [], "Do not create the volcano / difference plots.", action="store_true"),
]


def run(args: argparse.Namespace) -> int:
    kw = {o.dest: getattr(args, o.dest) for o in OPTS}
    kw["contrasts"] = kw["contrasts"] or []
    run_joint(JointConfig(**kw))
    return 0
