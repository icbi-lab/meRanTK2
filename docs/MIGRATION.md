# meRanTK 2 (Python): migrating from meRanTK 1.3 (Perl)

meRanTK 2 reimplements every tool of the Perl toolkit in Python. The algorithms are the same, and
they were checked against the Perl tools on the bundled test data (see "Verification" below). A
number of bugs were fixed along the way, so some results differ intentionally. Each difference is
listed in this document.

## Installation

```bash
conda env create -f merantk-py.yml   # Python, pysam, numba, scipy, matplotlib, bowtie2, hisat2, STAR
conda activate merantk-py
pip install ./python                 # installs `merantk` and the legacy `meRan*` commands
```

The bundled `extutil/` binaries, the PAR packed executables and the Perl module dependencies
(Bio::DB::Sam, GD, Parallel::ForkManager, Math::CDF, Text::NSP) are no longer needed. The
aligners are looked up on `PATH`, or you can set them with `--bowtie2`, `--hisat2` or `--star`.

## Command line

There is a new entry point with subcommands and GNU style options:

| Perl tool       | new command           | legacy command (still works) |
|-----------------|-----------------------|------------------------------|
| `meRanT`        | `merantk t ...`       | `meRanT mkbsidx/align ...`   |
| `meRanGh`       | `merantk gh ...`      | `meRanGh mkbsidx/align ...`  |
| `meRanGs`       | `merantk gs ...`      | `meRanGs mkbsidx/align ...`  |
| `meRanCall`     | `merantk call ...`    | `meRanCall ...`              |
| `meRanCompare`  | `merantk compare ...` | `meRanCompare ...`           |
| `meRanAnnotate` | `merantk annotate ...`| `meRanAnnotate ...`          |
| `util/estimateSizeFactors.pl` | `merantk util size-factors` | |
| `util/mkRefSeq2GeneMap.pl`    | `merantk util refseq2gene`  | |
| `util/bedISgff.pl`            | `merantk annotate --bed ...` | |

The legacy commands accept every option spelling of the Perl tools: `-mBQ 30`, `--minBaseQ 30`,
`-minBaseQ 30`, `-sc 5`, `--star_outFilterScoreMinOverLread 0.4`, `-hisat2_score-min ...` and so
on. They also accept the new spellings. `merantk <tool> --help` lists the options.

Mapping of the most used options:

* **meRanCall:**
  * `-mBQ` → `--min-base-qual`, `-mcov` → `--min-cov`, `-mc` → `--min-c`
  * `-mr` → `--min-meth-rate`, `-mutR` → `--min-mut-rate`
  * `-sc` → `--seq-context`, `-md` → `--max-dup`
  * `-cr` → `--conversion-rate`, `-gcr` → `--gene-conv-rate`, `-ccr` → `--calc-conv-rate`
  * `-cSeqID` → `--control-seq-id`, `-exSeqID` → `--exclude-seq-id`
  * `-ei` → `--error-interval`, `-fet` → `--fisher`, `-fdrRate` → `--fdr-rate`
  * `-np` → `--narrow-peak`, `-rUP` → `--report-unmethylated`, `-zg` → `--zg`, `-aza` → `--aza`
  * `-bi` → `--regions`, `-Cco` → `--c-cutoff`, `-rl` → `--read-length`, `-rd` → `--read-dir`
  * `-fs5/-fs3/-rs5/-rs3` → `--fskip5/--fskip3/--rskip5/--rskip3`
* **Aligners:**
  * `-f/-r` → `--fastq-fwd/--fastq-rev`, `-o` → `--out-dir`, `-S` → `--sam`
  * `-MM` → `--save-multimappers`, `-un` → `--unmapped`, `-ud` → `--unal-dir`
  * `-ob` (`--no-bam`) and `-ds` (`--delete-sam`) are accepted but ignored, see
    [BAM only output](#bam-only-output); `-bg` → `--bedgraph`
  * `-mbp` → `--mbias-plot`, `-fmo` → `--fix-mate-overlap`, `-hcmo` → `--hard-clip-overlap`
  * `-dt` → `--dovetail`, `-fn` → `--first`, `-qso` → `--qs-offset`
  * `-iqc` → `--illumina-qc`, `-fDir` → `--force-dir`
  * Index options: `-fa` → `--fasta`, `-id` → `--index-dir`, `-x` → `--index` (meRanT)
* **STAR and HISAT2 parameters:**
  * Either use the legacy `--star_<name> value` / `--hisat2_<name> value` options,
  * or use `--star-opt name=value` / `--hisat2-opt name=value`. These can be given several times.

New options:

* `--workers N` (aligners): number of processes that post-process alignments.
* `--region-size` (call): size of the regions that are processed in parallel.
* `--legacy-binom` (call): use the old binomial test, see below.
* `-o/--out-dir` (compare): output directory. Before, files were always written to the current directory.

## BAM only output

meRanTK 1.x wrote a SAM file and then converted it into a sorted BAM file. meRanTK 2 writes
compressed BAM files only.

| step | meRanTK 1.x | meRanTK 2 |
|---|---|---|
| converted reads | uncompressed FASTQ files in the temp directory, written before the aligners start | streamed to the aligners through named pipes (FIFOs) while they run; nothing is written to disk |
| aligner output | SAM via pipe, written to `<name>.sam` (plus a temporary SAM body); STAR (`PairedKeepInputOrder`) also buffered not yet consumed output in thousands of `Aligned.out.sam.chunkN` files | SAM via pipe, kept in memory per batch, never written to disk. STAR output is put back into input order in memory, so STAR writes no chunk files |
| unique alignments | `<name>.sam`, then `<name>_sorted.bam` + `.bai` | `<name>_sorted.bam` + `.bai`, streamed into `samtools sort` |
| multi mappers (`-MM`) | `<name>_multimappers.sam`, then `..._sorted.bam` | `<name>_multimappers_sorted.bam` + `.bai` |
| `-ob` / `-ds` | keep only SAM / delete SAM after conversion | accepted and ignored (a warning is printed) |
| bedGraph (`-bg`), m-bias | from the sorted BAM | from the sorted BAM / during processing (unchanged) |
| meRanCall input | SAM or BAM; SAM converted to `<name>_sorted.bam` | BAM. SAM from meRanTK 1.x is still accepted and converted once into `<name>_sorted.bam` (reused on later runs) |
| meRanCall `-gcr`, bedGraph | – | read per-sequence read counts from the BAM index and skip sequences without reads |

Other differences:

* `-S name.sam` (or `name.bam`, or just `name`) only sets the base name. Existing command lines
  therefore produce the same `<name>_sorted.bam` files as before, just without the SAM file.
* The BAM header contains all `@SQ` lines of the reference. meRanTK 1.x kept only the sequences
  with alignments, which is impossible when streaming. Downstream tools are not affected;
  meRanCall skips sequences without reads using the BAM index.
* The header has `@PG` lines for the aligner, for meRanTK (with the full command line) and for
  samtools sort.

## Performance

* **meRanCall:**
  * Pileups are no longer evaluated read by read in Perl callbacks. All reads of a region are
    gathered once and counted by a compiled (numba) kernel. Statistics are vectorised.
  * On the test data it is 3-170x faster than the Perl tool at the same number of processes. For
    example, meRanGh paired-end calls take 3 s instead of 8.5 min, mostly because gene
    conversion rates are no longer computed with one process per gene.
  * Results are written in genomic order and are the same whatever the number of processes.
* **Aligners:**
  * The bisulfite converted reads are not written to disk. One converter process per aligner
    streams them through named pipes while the aligner runs (one per aligner, so that an aligner
    waiting for its output to be read never stalls the input of the other one). Before, two
    uncompressed FASTQ files (about 2 × 28 GB for 100 M read pairs) were written before the
    aligners could start.
  * STAR no longer runs with `--outSAMorder PairedKeepInputOrder`. With several threads, that
    option makes STAR write every mapped chunk to a temporary file (`Aligned.out.sam.chunkN`,
    one per ~50 000 reads) and hand them out in order. Whenever post-processing was slower than
    STAR, these files piled up (more than 1 000 files and about 40 GB per genome for 100 M pairs).
    The converted reads are now named by their running number and the output is reordered in
    memory (the window is bounded by STAR's threads × chunk size). STAR blocks when its output
    is not consumed, so nothing piles up on disk. Alignments are identical.
  * HISAT2 is started through its aligner binary (`hisat2-align-s` or `hisat2-align-l`, the one
    the `hisat2` wrapper would choose): the Perl wrapper does not accept named pipes. Results are
    identical (`--read-lengths` from the wrapper only matters for repeat indexes).
  * The aligner output is merged with the original reads in a single streaming pass. The main
    process only attaches the raw SAM lines to the reads: a separate reader process reads and
    filters the input FASTQ files and hands them over in batches of FASTQ text, and splitting,
    parsing and analysis happen in the worker processes, which return one text block per batch.
    Gzip input is decompressed in a background thread, unmapped reads are compressed with
    multi-threaded ISA-L. On a 400 000 pair benchmark (16 threads) meRanGh went from 60 s to 20 s
    and meRanGs from 83 s to 48 s (33 s of which STAR spends loading the genome). Alignments are
    identical.
  * Alignments can be post-processed by several worker processes (`--workers`).
  * Alignments are streamed straight into a multi-threaded `samtools sort`. No SAM file is
    written and no SAM to BAM conversion step is needed.
  * Output is deterministic.

### Speed test results

Both implementations were run on the bundled `testdata/` with 4 threads/processes (`-t 4` /
`-p 4`), on the same machine and with the same aligner versions (Bowtie2 2.4.5, HISAT2 2.2.1,
STAR 2.7.10a). The times are wall clock times measured with `/usr/bin/time`.

| run | input | Perl 1.3 | Python | speed-up | Python peak memory |
|---|---|---|---|---|---|
| meRanGh align, single-end (`-bg -MM -un`) | 100,000 reads | 18.6 s | 4.4 s | 4.2x | 1.1 GB |
| meRanGh align, paired-end (`-mbp -dt -MM -un -bg`) | 49,928 pairs | 36.0 s | 7.9 s | 4.6x | 1.1 GB |
| meRanGs align, single-end (`-bg -MM -un`) | 100,000 reads | 1 min 25 s | 1 min 14 s | 1.1x | – |
| meRanCall, meRanGh single-end BAM (`-md 5 -cr 0.99 -bed63 -sc 5`) | chr19 | 11.4 s | 3.8 s | 3.0x | 0.46 GB |
| meRanCall, meRanGh paired-end BAM, gene conversion rates (`-gcr -fdr 0.05 -np -bed63`) | chr19 | 8 min 35 s | 3.1 s | 166x | 0.62 GB |

Notes:

* The aligner runs include the aligners themselves, BAM sorting/indexing and bedGraph creation. For
  meRanGs, most of the time goes into STAR (loading the C2T and G2A genomes and aligning), so the
  gain is small there.
* The large meRanCall speed-up with `-gcr` comes from computing the gene conversion rates in the
  same pass as the calls. The Perl tool ran a separate pileup process for every gene.
* The Python peak memory includes the aligner processes (for example the HISAT2 indexes). The
  Perl peak memory is not listed because `/usr/bin/time` did not count its aligner child
  processes, so the numbers are not comparable.
* `scripts/bench.sh [THREADS]` re-runs the Python measurements. It needs the Perl
  reference logs from `scripts/make_golden.sh`.

#### Real data: mouse RNA-BSseq, 98.5 M read pairs

One paired-end, reverse stranded sample (2 × 151 bp, adapter trimmed with Trim Galore) on
GRCm39 + ERCC92, the same STAR BS index and the same options as the production Perl pipeline
(meRanGs `-MM -un -mbp -sjO 150 -dt -star_outFilterScoreMinOverLread 0.40`, meRanCall `-gref -md 20
-cr 0.90 -mcov 20 -mc 3 -mr 0.1 -fet -ei 0.1 -sc 10 -fdr 0.01 -bed63 -np -gcr`), Slurm nodes with
96 cores. The Perl run reverse complemented both mates beforehand (`fastx_reverse_complement`),
the Python run used `--strandedness auto` (detected: reverse).

| step | Perl 1.3 | Python, before the streaming changes | Python |
|---|---|---|---|
| meRanGs align | 9 h 58 min (22 threads) | 2 h 48 min (32 threads) | 53 min (32 threads, 92 GB peak memory) |
| temporary disk space | ≥ 56 GB converted FASTQ + STAR chunk files | 56 GB + up to ~2 000 STAR chunk files (~80 GB) | 5.3 GB (samtools sort chunks only) |
| meRanCall | 6 h 29 min (44 processes) | – | 1 min 54 s (48 processes) |

The alignments of the last two Python runs are identical (BAM records, multi mappers, unmapped
reads, m-bias tables). Compared with the Perl run, 14% more read pairs are mapped uniquely
(127.7 M vs. 111.6 M records), because the mates now keep their sequenced orientation instead of
being reverse complemented into dovetailing pairs. 84% of the Perl FDR 0.01 sites are called again
(1 396 vs. 1 387 sites), at a median coverage of 63 instead of 56 reads.

## Intentional differences (bug fixes)

### meRanCall

1. **Binomial methylation state test.** The p-value is now P(X ≥ k) for X ~ Bin(cov, 1-CR), as in
   Lister et al. 2009. The Perl tool computed P(X > k). `--legacy-binom` restores the old
   behaviour.
2. **p-value precision.** p-values come from the exact survival function. Perl computed
   `1 - CDF`, which reports 0 below about 1e-16. The score still uses `max(p, 1e-20)`, so scores
   are on the same scale as before.
3. **Fisher's exact test.** The two-sided test now sums all tables that are at most as likely as
   the observed one (the R / scipy definition). In symmetric cases, Text::NSP returned half of
   this value.
4. **Deletions.** Positions inside a read deletion are no longer counted. samtools 0.1.x reported
   them with the base that follows the deletion. Bases immediately before an indel are still
   ignored, as before.
5. **5'/3' read end skipping (`-fs5/-fs3/-rs5/-rs3`).** The 3' (and the reversed read's 5') limit
   kept one base too many. Exactly the requested number of bases is now skipped.
6. **`-rd rf` in genome mode.** First-mate forward and second-mate forward reads were assigned to
   the wrong strand complementation. The `rf` orientation is now the exact mirror of `fr`.
7. **Sequence context and reference base near the start of a sequence.** For positions closer
   than `-sc` bases to the start of a transcript or chromosome, the Perl tool reported the base at
   position 1 as the reference base, which could even turn into a spurious call. At the end of a
   sequence the context was not case-formatted. Both are fixed.
8. **No `-sc`.** The `seqContext` column contains the reference base instead of an empty field.
9. **FDR output.**
   * The adjusted p-value column now sits under its header (`..._adj` after `p-value_mRate`).
   * In the FDR BED files, the name is the candidate name (it used to be the context) and the
     p-value column is -log10 of the adjusted p-value (it used to be the CI bound).
10. **narrowPeak files** follow the ENCODE specification:
    * signalValue = methylation rate
    * pValue = -log10(p)
    * qValue = -log10(adjusted p), in FDR files only, -1 otherwise
    * peak = 0

    The Perl tool wrote the raw p-value and the coverage in these columns.
11. **Gene-specific conversion rate (`-gcr`), recomputed:**
    * Each covered C (strand-specific) is assigned to the innermost gene on the same strand
      (largest start that contains it, end inclusive), or else to the genome-wide intergenic pool.
    * The gene conversion rate is 1 - ΣC/Σ(C+T) over its Cs.
    * The Perl implementation forked one process per gene and kept the counts of a random gene
      of each process. Its intergenic pool consisted only of positions inside gene regions, and a
      strand with a single gene captured every downstream position.
    * **New:** `--gene-conv-rate` also works without a GTF when `--zg` is given (meRanT/
      transcriptome alignments): the gene is the one the read was aligned to (the ZG tag), not a
      GTF position lookup. Perl meRanTK had no gene-specific conversion rate for `-tref` mode.
12. **Aza mode.** For `MV` sites the gene-specific CR used in the statistics is now also reported
    in the CR column.
13. **Summary.** "Total analyzed C to T conversion rate" is now 1 - C/(C+T). It used to be
    1 - C/T.
14. **Region BED files (`-bi`).** BED starts are treated as 0-based, overlapping regions are merged
    and region chunks no longer overlap by one base. Before, positions at chunk borders could be
    reported twice.
15. **Output order and names.** Rows are sorted by sequence (BAM header order), position and
    strand. `m5C_N` names follow that order. The Perl output order depended on process
    scheduling.
16. **Missing ZG tag with `-zg`.** The gene name is `-` instead of an empty field.
17. **Original read length (`-rl`).**
    * The default is `auto` instead of 100: the length is estimated per mate from the BAM file
      (longest read including hard clipped bases) when a 3' skip is set.
    * Mate 1 and mate 2 may have different lengths (`-rl 151,141`). Perl applied one length to
      both mates.
    * An explicit `-rl N` behaves as before.
18. **Fisher's exact test with a gene-specific conversion rate (`-fet -gcr`).** Perl tested every
    site against the expected counts int(cov × (1 − CR)) and cov minus that, also when CR was the
    gene's rate. Gene non-conversion rates are typically a few per mille, so below a coverage of a
    few hundred the expected row was 0 unconverted Cs whatever the gene's rate, and the gene rate
    did not reach the test. The site is now tested against the gene's observed unconverted and
    converted Cs (its own counts excluded). With well covered genes this is more powerful than the
    expected row of only cov observations, so more sites can be significant: the expected row also
    acted as a hidden threshold of about 8 unconverted Cs. Raise `--min-c` (8 restores the 1.x
    stringency, see USAGE.md "Statistics"). The global `-cr` without `-gcr` keeps the expected row.
    The new `--local-bg` window is tested the same way.

### Aligners (meRanT, meRanGh, meRanGs)

1. **Unmapped reads.**
   * Unmapped reads are counted in the statistics even without `-un`.
   * The `_unmapped.fastq` files contain all unmapped reads. meRanT lost about 7% of them.
2. **meRanT `--mode` default: `local`, was `end-to-end`.** `end-to-end` cannot soft-clip, so on
   reads of ~100bp+ a single mismatch near a read end (sequencing error, SNP, untrimmed adapter)
   rejects the whole read rather than just that end. On real 150bp paired-end data this rejected
   38% of read pairs outright; with `local` it dropped to 2.6%, and `merantk compare`/`merantk
   joint` significant-site counts rose to the same range as the genome aligners (meRanGs/meRanGh)
   on the same data. Use `--mode end-to-end` to match 1.x exactly, e.g. for short reads.
3. **meRanT ambiguity resolution.**
   * Ambiguities recorded before a strictly better alignment was found are discarded.
   * A multi-gene (MG) ambiguity is no longer cleared when a longer transcript of the same gene
     becomes the best hit.
4. **meRanT `-fmo`.** MD and NM are updated in the output records. Before, they were only
   updated in memory.
5. **Mate overlap clipping (`-fmo`, all aligners)** is a clean re-implementation. CIGAR, POS, MD,
   NM (and SEQ/QUAL for `-hcmo`) are always consistent. The Perl code produced invalid MD strings
   and negative NM values for spliced or soft-clipped mates.
6. **meRanGs single-end reverse reads (`-r` only).** The original sequence was restored without
   reverse complementing reverse alignments. The orientation now always follows the SAM flag, as
   meRanGh already did.
7. **meRanGh/meRanGs unique vs. multi mapper decision (one alignment on one genome, several on the
   other).**
   * The read is unique only if its single alignment scores strictly better than all
     alternatives.
   * Otherwise all alternatives scoring at least as well, plus the single alignment, are reported
     as multi mappers.
   * The Perl code depended on the order of the alternatives, and an indexing bug could drop or
     misnumber records.
8. **Discordant alignment statistics** no longer count unmapped pairs.
9. **Read names.**
   * Single-end output of meRanGh/meRanGs no longer carries a `/1` suffix.
   * The aligners still receive the same names as before (`name/1`, `name/2`), because HISAT2
     and Bowtie2 seed their random number generators with the read name.
9. **Quality encoding.** `--phred33/--phred64` is always passed to Bowtie2. The Perl tool only
   passed it when the offset was auto-detected.
10. **bedGraph.**
    * Coverage counts aligned bases (no deletions, no introns), as before.
    * Intervals are correct half-open BED intervals (the last interval of a chromosome was off by
      one).
    * Chromosomes are written in BAM header order.
    * `--bg-scale log2/log10` works. The Perl option could never be activated.
11. **m-bias plots** are drawn with matplotlib. A table with the per-position counts
    (`*_m-bias_*.txt`) is written next to each plot.
    * The last C of the aligned part of a read was not counted before.
    * Single-end reverse reads (`-r` only) produce a plot (`_m-bias_rev.png`). The Perl tool
      plotted the empty forward data.
12. **Option order of STAR/HISAT2 calls** is deterministic (it was Perl hash order).
13. **HISAT2 thread count.** HISAT2 learns splice sites while aligning, so its results depend
    slightly on the number of threads. Each HISAT2/STAR instance gets `threads/2` threads; Perl
    used `(threads-3)/2+1`.

14. **Library strandedness (`--strandedness auto|forward|reverse`, new).**
    * meRanTK 1.x assumed forward stranded libraries. Reverse stranded data had to be passed with
      swapped `-f/-r` files (paired-end) or with `-r` (single-end), followed by
      `meRanCall -rd rf`.
    * meRanTK 2 infers the strandedness from the C/G content of the converted reads (default
      `auto`) and swaps the mate roles or uses the reverse read path itself.
    * The resulting read orientation is stored in the BAM header. `meRanCall -rd` now defaults to
      `auto`, which reads it.
    * For BAM files without this header (e.g. from meRanTK 1.x) `fr` is used, as before.

15. **Alignment statistics.** The summary counts read pairs (paired-end) or reads, and every read
    has exactly one outcome: uniquely aligned (both mates / one mate), multi-mapping, not aligned,
    or rejected by filters. The Perl tools counted mates and derived "multimapper reads" as
    `total - unique - unmapped`, so QC-filtered reads, reads whose alignments were all filtered
    out and the dropped mate of half-filtered pairs were reported as multi mappers. New: RNA strand
    (C2T/G2A genome), spliced reads, mismatch/indel rate, soft clipping, mate overlap, and a
    `<name>_stats.tsv` table. The meRanCall summary was rewritten in the same way (read and base
    level filters, coverage of reference Cs, conversion rate distribution, calls); its TSV is
    `<result>_stats.tsv`. The conversion rates themselves are unchanged. Both write summary plots
    (`<name>_stats.png`, new; `--no-plots` to skip) and the
    histograms behind them (`<name>_hist.tsv`), which the Nextflow pipeline turns into MultiQC
    sections.

16. **Optional conversion filters (new).** Per-read filters on the reference Cs a read covers
    (`--c-count ref`, `--read-nonconv-alpha`, `--c-cluster`) and a local non-conversion background
    (`--local-bg`, column `localNC`) address false positives from unconverted structured RNA.
    They are off by default; the results of existing options do not change.

17. **Counting at given sites and the gene conversion table (new).** `--sites FILE --counts-only`
    counts a sample at a list of sites (section 8.6 of USAGE.md); with `--gene-conv-rate` the
    conversion rate of every gene is written to `<result>_gene_cr.tsv`.

18. **`merantk t id2gene` (new).** Writes meRanT's transcript -> gene map from a GTF alone, with no
    transcript FASTA involved: the gene and the spliced transcript length both come from the GTF's
    exon structure. meRanTK 1.x had no equivalent; the map had to be built by hand or with
    `merantk util refseq2gene` (RefSeq FASTA headers only).

### meRanCompare

1. **p-value columns.** The methylation state and methylation rate p-values are read from the
   `p-value_mState` and `p-value_mRate` columns, located through the header. The Perl tool read
   columns 15/16, which since meRanCall 1.2 are the confidence interval bounds.
2. **CMH test without information** (zero variance in all strata) gives p = NaN, which is not
   significant. The Perl tool returned p = 0, which marked identical sites as highly significant.
3. **Replicates with an empty 2x2 table** no longer shift the replicate index of the following
   tables.
4. **Headers.** The `norm(...)` columns of condition A/B are labelled with A/B.
5. **Output order.** Output is sorted by position, and `m5C_N` names are deterministic.

6. **Complete comparison (new, additive).** `compare_<A>_vs_<B>.tsv`, `_stats.tsv`, `_hist.tsv` and
   `.png` are written next to the unchanged meRanCompare files (`--no-extended` omits them): every site
   of the union is tested, with the Newcombe interval of the rate difference, the Mantel-Haenszel odds
   ratio, the Breslow-Day test, replicate agreement and BH over all tests (the meRanCompare FDR file
   adjusts only the sites that passed `--sig`).

### meRanAnnotate

1. **Interval search.** An interval index finds all overlapping features, including nested ones
   that the Perl binary search missed.
2. **Coordinates.** meRanCall positions are 1-based, and a feature ending one base before a
   position is no longer reported as overlapping.
3. **Strand.** Query strand `.` matches features on any strand. Before, it matched nothing.
4. **Distances (`-rd`)** are printed next to the feature they belong to. Before, they were
   printed in search order next to alphabetically sorted names.
5. **Missing chromosomes.** Positions on chromosomes that are absent from the annotation are
   reported as `no_feature` instead of being dropped.
6. **GTF attribute values** are written without quotes.

### util

* **`size-factors`** ignores features with a zero count in any sample, as DESeq's median-of-ratios
  method requires. Before, zeros entered as log(1).
* **`refseq2gene`** reports `Unknown` for headers without a gene symbol. Before, it repeated the
  previous gene.

## Verification

`scripts/make_golden.sh` runs the original Perl tools on `testdata/`. The resulting
outputs are then compared with the Python implementation:

* **meRanCall:**
  * `tests/golden/run_call_golden.py` runs 22 meRanCall configurations. These cover m5C
    and Aza mode, duplicate filtering, end skipping, FDR, BED output and the summaries.
  * With `--legacy-binom --legacy-pileup`, which emulate the old binomial test and the old
    samtools 0.1.x deletion/end-skip behaviour, the result tables are identical to the Perl
    output. Only p-values differ, within the precision Perl could resolve.
  * The exceptions are the intentionally changed gene conversion rate (`-gcr`), the
    transcript-start reference base fix and the Fisher test convention. `pytest -m golden` runs
    this comparison.
* **meRanT:** SE alignments, multi mappers and the ambiguity report are identical.
* **meRanGh:**
  * Mapping statistics are identical.
  * SAM records are identical except for one read that HISAT2 aligned differently (HISAT2
    thread dependence) and the MD/NM values that the Perl `-fmo` code computed wrongly.
* **meRanGs:**
  * Mapping statistics are identical.
  * SAM records of unique and paired-end multi mappers are identical.
  * Single-end multi mapper output differs only by the records the Perl indexing bug dropped
    (aligner fix 6).
* **meRanCompare and meRanAnnotate:** identical except for the fixes listed above.

### merantk joint (new)

Replicate-aware analysis on the counts of all samples at the union of the called sites
(`merantk call --counts-only`): pooled consensus calls per group and differential methylation with a
beta-binomial model (shrunken per-site dispersion, Wald test with a t distribution, independent
filtering on the coverage). It complements `merantk compare` (CMH test, unchanged); see section 9.1 of
USAGE.md. Covariates are not supported yet. The consensus tests only sites whose reference base is a C
(`--non-c-ref` restores the earlier behaviour of also testing MV sites, a C read at a reference T/A/G).

### merantk compare: complete comparison (new)

Unit tests check the Mantel-Haenszel odds ratio against a hand computation, the Newcombe intervals
against the published examples of Newcombe (1998, Table II: 56/70 - 48/80 = 0.2000 (0.0524, 0.3339);
9/10 - 3/10 (0.1705, 0.8090)), the Breslow-Day test on homogeneous and opposite strata, the site classes
with counts tables, and that BH over all tests does not call more than expected under the null.

### meRanAnnotate: site classification (new)

`merantk annotate --classify` adds gene, biotype, region (CDS / UTRs / non-coding exon / intron /
intergenic), mRNA position, motif class, known-site and SNP flags and, optionally (ViennaRNA,
`--structure`, also without `--classify`), a flag for sites in a stable secondary structure, which can
resist conversion; `--summary` writes a table, histograms and a plot. The plain
annotation of meRanAnnotate is unchanged (section 10.1 of USAGE.md).
