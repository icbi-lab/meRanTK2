"""Command line interface of ``merantk call`` / legacy ``meRanCall``."""

from __future__ import annotations

import argparse

from ..cli.options import Opt
from .caller import CallConfig, run_call

DESCRIPTION = "Call m5C (RNA-BSseq) or Aza-IP sites from reads aligned with meRanT/meRanGs/meRanGh."

G_IO = "input/output"
G_FILT = "filters"
G_STAT = "statistics"
G_OUT = "output options"

OPTS = [
    Opt("fasta", ["-f", "--fasta"], ["fasta", "f"], "Reference FASTA used for the alignment.", required=True,
        group=G_IO),
    Opt("bam", ["-s", "--bam"], ["sam", "bam", "s"], "Alignments (BAM, or SAM which will be sorted/indexed).",
        required=True, group=G_IO),
    Opt("out", ["-o", "--out"], ["result", "o"], "Result file.", group=G_IO),
    Opt("gref", ["--gref"], ["genomeDBref", "gref"], "Reads were aligned to a genome.", action="store_true",
        group=G_IO),
    Opt("tref", ["--tref"], ["transcriptDBref", "tref"], "Reads were aligned to a transcriptome.",
        action="store_true", group=G_IO),
    Opt("procs", ["-p", "--procs"], ["procs", "p"], "Number of worker processes.", type=int, default=1,
        group=G_IO),
    Opt("regions_bed", ["--regions"], ["regions", "bi"], "Only call sites in the regions of this BED file.",
        group=G_IO),
    Opt("chr_prefix", ["--chr-prefix"], ["chrRrefix", "cpf"], "Prefix added to BED chromosome names.",
        default="", group=G_IO),
    Opt("region_size", ["--region-size"], [], "Size of the regions processed in parallel.", type=int,
        default=2_000_000, group=G_IO),
    Opt("fskip5", ["--fskip5"], ["fskip5", "fs5"], "Bases to ignore at the 5' end of forward reads.",
        type=int, default=0, group=G_FILT),
    Opt("fskip3", ["--fskip3"], ["fskip3", "fs3"], "Bases to ignore at the 3' end of forward reads.",
        type=int, default=0, group=G_FILT),
    Opt("rskip5", ["--rskip5"], ["rskip5", "rs5"], "Bases to ignore at the 5' end of reverse reads.",
        type=int, default=0, group=G_FILT),
    Opt("rskip3", ["--rskip3"], ["rskip3", "rs3"], "Bases to ignore at the 3' end of reverse reads.",
        type=int, default=0, group=G_FILT),
    Opt("read_len", ["--read-length"], ["readLength", "rl"],
        "Original (untrimmed) read length; the 3' skip is reduced by the bases trimmed from a read. "
        "'auto' estimates it per mate from the BAM file (longest read); N applies to both mates, "
        "N1,N2 gives mate 1 and mate 2 separately.", type=str, default="auto", group=G_FILT),
    Opt("qs_offset", ["--qs-offset"], ["QSoffset", "qso"], "Base quality score offset (33 or 64).", type=int,
        default=33, choices=[33, 64], group=G_FILT),
    Opt("read_dir", ["--read-dir"], ["readDir", "rd"],
        "Read orientation (fr, rf or auto: as recorded by the meRanTK 2 aligners in the BAM header, else fr).",
        default="auto", choices=["fr", "rf", "auto"], group=G_FILT),
    Opt("c_cutoff", ["--c-cutoff"], ["C_cutoff", "Cco"], "Ignore reads with more than this number of Cs.",
        type=int, default=3, group=G_FILT),
    Opt("c_count", ["--c-count"], [], "What --c-cutoff counts: Cs of the read ('read', default) or unconverted "
        "reference Cs among the reference Cs the read covers ('ref'; ignores mismatches and clipped bases).",
        default="read", choices=["read", "ref"], group=G_FILT),
    Opt("read_nonconv_alpha", ["--read-nonconv-alpha"], [],
        "Per read non-conversion test: a read is ignored if its number of unconverted reference Cs is "
        "significant (binomial, level ALPHA) given the number of reference Cs it covers and the global "
        "per read non-conversion rate (--nonconv-rate, default: estimated from the BAM). Replaces --c-cutoff.",
        type=float, default=None, group=G_FILT),
    Opt("nonconv_p0", ["--nonconv-rate"], [], "Per read non-conversion rate for --read-nonconv-alpha "
        "(default: estimated).", type=float, default=None, group=G_FILT),
    Opt("sites", ["--sites"], [], "With --counts-only: tab separated file of the sites to count (SeqID, "
        "position, strand +/-; a meRanCall result table qualifies).", default=None, group=G_IO),
    Opt("counts_only", ["--counts-only"], [], "Do not call: write the counts, conversion rate and local "
        "background at the --sites (-o) for the joint analysis of replicates (merantk joint).",
        action="store_true", group=G_IO),
    Opt("gene_cr_table", ["--gene-cr-table"], [], "Gene conversion rates (<result>_gene_cr.tsv of a call run), "
        "used with --counts-only and --gtf to give the same background as the call.", default=None, group=G_STAT),
    Opt("local_bg", ["--local-bg"], [], "Local non-conversion background: the non-conversion rate over the "
        "reference Cs within +-W bases of a site (the site excluded) replaces the gene / global rate when it is "
        "higher (0: off). Adds the column localNC.", type=int, default=0, group=G_STAT),
    Opt("local_bg_min", ["--local-bg-min"], [], "Minimum number of C+T observations in the --local-bg window "
        "(else the gene / global rate is used).", type=int, default=20, group=G_STAT),
    Opt("c_cluster", ["--c-cluster"], [], "Ignore reads with N unconverted Cs within W reference bases "
        "(N:W, e.g. 3:20), a sign of unconverted structured RNA.", default="", group=G_FILT),
    Opt("min_meth_rate", ["--min-meth-rate"], ["minMethR", "mr"], "Minimum methylation rate.", type=float,
        default=0.2, group=G_FILT),
    Opt("min_mut_rate", ["--min-mut-rate"], ["minMutR", "mutR"], "Minimum mutation rate.", type=float,
        default=0.8, group=G_FILT),
    Opt("min_base_q", ["--min-base-qual"], ["minBaseQ", "mBQ"], "Minimum base quality.", type=int,
        default=30, group=G_FILT),
    Opt("min_cov", ["--min-cov"], ["minCov", "mcov"], "Minimum coverage.", type=int, default=20,
        group=G_FILT),
    Opt("min_c", ["--min-c"], ["minC", "mc"], "Minimum number of Cs.", type=int, default=3, group=G_FILT),
    Opt("snr", ["--snr"], ["signalToNoise", "snr"], "Minimum signal to noise ratio.", type=float,
        default=0.9, group=G_FILT),
    Opt("max_dup", ["--max-dup"], ["maxDup", "md"], "Maximum duplicates per position (0: no filter).",
        type=int, default=0, group=G_FILT),
    Opt("exclude_seq_ids", ["--exclude-seq-id"], ["excludeSeqID", "exSeqID"],
        "Sequence to exclude (repeatable).", action="append", default=None, group=G_FILT),
    Opt("conversion_rate", ["--conversion-rate"], ["conversionRate", "cr"],
        "Global C->T conversion rate used for p-values (unset: test against sequencing error).",
        type=float, default=None, group=G_STAT),
    Opt("gene_conv_rate", ["--gene-conv-rate"], ["geneConvRate", "gcr"],
        "Estimate and use gene specific conversion rates (needs --gtf).", action="store_true", group=G_STAT),
    Opt("gtf", ["--gtf"], ["gtf"], "GTF file for gene specific conversion rates.", group=G_STAT),
    Opt("calc_conv_rate", ["--calc-conv-rate"], ["calcConvRate", "ccr"],
        "Only estimate the conversion rate from control sequences.", action="store_true", group=G_STAT),
    Opt("control_seq_ids", ["--control-seq-id"], ["controlSeqID", "cSeqID"],
        "Control sequence for --calc-conv-rate (repeatable).", action="append", default=None, group=G_STAT),
    Opt("error_interval", ["--error-interval"], ["errorInterval", "ei"],
        "Error interval for the methylation rate p-value.", type=float, default=0.0, group=G_STAT),
    Opt("fisher", ["--fisher"], ["fisherTest", "fet"], "Use Fisher's exact test for the methylation state.",
        action="store_true", group=G_STAT),
    Opt("legacy_binom", ["--legacy-binom"], [],
        "Use P(X > k) instead of P(X >= k) for the binomial methylation state test (meRanTK <= 1.3).",
        action="store_true", group=G_STAT),
    Opt("legacy_pileup", ["--legacy-pileup"], [], "", action="store_true", group=G_STAT),  # testing only
    Opt("fdr", ["--fdr"], ["fdr"], "Control the FDR at this level.", type=float, default=None, group=G_STAT),
    Opt("fdr_rate", ["--fdr-rate"], ["fdrRate"], "Use the methylation rate p-value for FDR control.",
        action="store_true", group=G_STAT),
    Opt("aza", ["--aza"], ["azaMode", "aza"], "Aza-IP mode (C->G conversions).", action="store_true",
        group=G_STAT),
    Opt("report_up", ["--report-unmethylated"], ["reportUP", "rUP"], "Report unmethylated mutated bases.",
        action="store_true", group=G_OUT),
    Opt("bed63", ["--bed63"], ["bed63"], "Write a BED6+3 file (genome only).", action="store_true",
        group=G_OUT),
    Opt("narrow_peak", ["--narrow-peak"], ["narrowPeak", "np"], "Write a narrowPeak file (genome only).",
        action="store_true", group=G_OUT),
    Opt("seq_context", ["--seq-context"], ["seqContext", "sc"], "Report this many flanking bases.", type=int,
        default=0, group=G_OUT),
    Opt("no_plots", ["--no-plots"], [], "Do not plot the summary (<result>_stats.png).", action="store_true",
        group=G_OUT),
    Opt("have_zg", ["--zg"], ["haveZG", "zg"], "Use the ZG SAM tag (meRanT) as gene name.",
        action="store_true", group=G_OUT),
]


def parse_read_length(v: str) -> tuple[int | None, int | None]:
    v = str(v).strip().lower()
    if v in ("", "auto"):
        return None, None
    parts = [int(x) for x in v.split(",")]
    if len(parts) > 2 or any(p <= 0 for p in parts):
        raise ValueError(f"invalid --read-length: {v} (use auto, N or N1,N2)")
    return parts[0], parts[-1]


def parse_cluster(v: str) -> tuple[int, int]:
    v = str(v or "").strip()
    if not v:
        return 0, 0
    try:
        n, w = (int(x) for x in v.split(":"))
    except ValueError:
        raise ValueError(f"invalid --c-cluster: {v} (use N:W, e.g. 3:20)") from None
    if n < 2 or w < n:
        raise ValueError(f"invalid --c-cluster: {v} (N >= 2 and W >= N)")
    return n, w


def run(args: argparse.Namespace) -> int:
    kw = {o.dest: getattr(args, o.dest) for o in OPTS}
    kw["read_len"], kw["read_len2"] = parse_read_length(kw["read_len"])
    kw["c_cluster_n"], kw["c_cluster_w"] = parse_cluster(kw.pop("c_cluster"))
    kw["exclude_seq_ids"] = kw["exclude_seq_ids"] or []
    kw["control_seq_ids"] = kw["control_seq_ids"] or []
    run_call(CallConfig(**kw))
    return 0
