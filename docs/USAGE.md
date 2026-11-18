# meRanTK 2 user guide

meRanTK, the *methylated RNA analysis Tool Kit*, analyses RNA bisulfite sequencing (RNA-BSseq)
and 5-azacytidine-mediated RNA immunoprecipitation (Aza-IP) data. It aligns bisulfite-converted
reads to a transcriptome or a genome, calls 5-methylcytosine (m5C) sites, compares conditions and
annotates the sites with gene features.

This guide covers meRanTK 2, the Python implementation. If you know meRanTK 1.x (Perl), read
[MIGRATION.md](MIGRATION.md) for the option mapping and for the changes in results.

---

## Contents

1. [Overview](#1-overview)
2. [Installation](#2-installation)
3. [Command line conventions](#3-command-line-conventions)
4. [Typical workflows](#4-typical-workflows)
5. [Aligning to a transcriptome: `merantk t` (meRanT)](#5-aligning-to-a-transcriptome-merantk-t-merant)
6. [Aligning to a genome: `merantk gh` (meRanGh) and `merantk gs` (meRanGs)](#6-aligning-to-a-genome-merantk-gh-merangh-and-merantk-gs-merangs)
7. [Output of the aligners](#7-output-of-the-aligners)
8. [Calling m5C sites: `merantk call` (meRanCall)](#8-calling-m5c-sites-merantk-call-merancall)
9. [Comparing conditions: `merantk compare` (meRanCompare)](#9-comparing-conditions-merantk-compare-merancompare)
10. [Annotating sites: `merantk annotate` (meRanAnnotate)](#10-annotating-sites-merantk-annotate-meranannotate)
11. [Helper tools: `merantk util`](#11-helper-tools-merantk-util)
12. [Performance and resources](#12-performance-and-resources)
13. [Troubleshooting](#13-troubleshooting)

---

## 1. Overview

| tool | legacy name | purpose |
|---|---|---|
| `merantk t` | `meRanT` | Align reads to a transcriptome (Bowtie2). Transcript to gene aware handling of multi mappers. |
| `merantk gh` | `meRanGh` | Align reads to a genome with HISAT2 (spliced). |
| `merantk gs` | `meRanGs` | Align reads to a genome with STAR (spliced). |
| `merantk call` | `meRanCall` | Call m5C sites (bisulfite) or Aza-IP sites from the alignments. |
| `merantk compare` | `meRanCompare` | Find differentially methylated or enriched sites between two conditions. |
| `merantk annotate` | `meRanAnnotate` | Annotate sites or BED regions with GFF3/GTF features. |
| `merantk util size-factors` | `estimateSizeFactors.pl` | Library size factors for meRanCompare. |
| `merantk util refseq2gene` | `mkRefSeq2GeneMap.pl` | Transcript to gene map for meRanT. |
| `merantk util struct-calibrate` | (new) | Calibrate the structure flag with a knockout (section 11). |

### How bisulfite alignment works

Bisulfite treatment converts unmethylated cytosines to uracil, which is read as T, while m5C stays
C. A read therefore differs from its reference at almost every C. To align such reads, meRanTK
converts both sides:

* **Reads:**
  * Forward reads (mate 1) are converted C→T.
  * Reverse reads (mate 2) are converted G→A, because they are the reverse complement of the RNA.
* **References:**
  * The transcriptome (meRanT) is converted C→T.
  * The genome (meRanGh/meRanGs) is converted twice. A C→T genome receives reads from the + strand
    and a G→A genome receives reads from the - strand.

The converted reads are aligned. In the output the original read sequence is put back, and every
alignment is checked for the orientation expected for its strand. Reads that align equally well to
several places are kept apart from the unique alignments.

`merantk call` then counts, at every reference C (C on the + strand, G on the - strand), how many
reads still show a C (methylated) and how many show a T (converted). It tests whether the
methylation level is higher than expected from incomplete conversion or sequencing errors.

---

## 2. Installation

You need Linux or macOS, conda/mamba and, for alignment, Bowtie2, HISAT2 and/or STAR. The provided
environment installs all of them.

```bash
git clone https://github.com/icbi-lab/meRanTK2 && cd meRanTK2
conda env create -f environment.yml     # Python, pysam, numpy, numba, scipy, matplotlib, aligners
conda activate merantk-py
pip install .                           # installs `merantk` and the legacy `meRan*` commands
merantk --version
```

**Container.** `merantk.def` builds an Apptainer/Singularity image:

```bash
apptainer build merantk.sif merantk.def
apptainer exec merantk.sif merantk call --help
```

**Tested aligner versions:** Bowtie2 2.2.9 and 2.4.5, HISAT2 2.0.4 and 2.2.1, STAR 2.4.0k – 2.7.10a.
Dovetailing mates in meRanGs (`--dovetail`) need STAR ≥ 2.6.1d.

**Optional:** `python-isal` speeds up reading gzip-compressed FASTQ files. It is included in the
environment.

---

## 3. Command line conventions

* All tools are subcommands of `merantk`:

  ```bash
  merantk <tool> [<runmode>] [options]
  merantk <tool> [<runmode>] --help
  ```

  The aligners have two run modes: `mkbsidx` builds the bisulfite index and `align` aligns reads.

* **Legacy commands.** `meRanT`, `meRanGh`, `meRanGs`, `meRanCall`, `meRanCompare` and
  `meRanAnnotate` accept the original meRanTK 1.x options, for example `-mBQ 30`, `-sc 5`,
  `-gref`, `--star_outFilterScoreMinOverLread 0.4` or `-hisat2_score-min L,0,-0.2`. They also
  accept the new spellings. Existing pipelines keep working unchanged.

  ```bash
  # these two commands are equivalent
  meRanCall -p 8 -s sample_sorted.bam -f genome.fa -gref -o calls.txt -mBQ 30 -mcov 10 -cr 0.99 -sc 5
  merantk call -p 8 -s sample_sorted.bam -f genome.fa --gref -o calls.txt \
      --min-base-qual 30 --min-cov 10 --conversion-rate 0.99 --seq-context 5
  ```

* **Common options:**
  * Comma separated lists are used for several FASTQ files (`-f a.fq,b.fq`) and several result
    files (`compare -a x.txt,y.txt`).
  * `--debug` prints debugging information and full error tracebacks.
  * Log messages go to stderr. Summaries and statistics go to stdout and stderr, as in meRanTK 1.x.

* **Environment variables:**

  | variable | default for |
  |---|---|
  | `BS_BWT2IDX` | `merantk t align --index` |
  | `BS_HISAT2_IDX` | `merantk gh align --index-dir` |
  | `BS_STAR_IDX` | `merantk gs align --index-dir` |

---

### Failing child processes

If an aligner (STAR, HISAT2, Bowtie2) or one of the worker processes is killed, for example by the
out-of-memory killer of the batch system, merantk stops at once with an error that names the exit
status (a SIGKILL is reported as a probable out-of-memory kill) and the last lines of the aligner
log, instead of waiting for the lost process. Two `merantk gs align` STAR instances need about the
size of the index each (~28 GB for the human or mouse genome with annotation): give the job 100 GB.

## 4. Typical workflows

The examples use the test data in `testdata/` and run in a few minutes.

### 4.1 Transcriptome (e.g. tRNAs, rRNAs, RefSeq mRNAs)

```bash
# 1. transcript -> gene map (format: id<TAB>gene<TAB>length); here it is already provided
merantk util refseq2gene -f testdata/refSeq/mm10.refSeqRNA-noPRED.500.fa -m t2g.map

# 2. bisulfite index
merantk t mkbsidx --fasta testdata/refSeq/mm10.refSeqRNA-noPRED.500.fa --index-dir idx/meRanT -t 4
#    -> prints the index name, e.g. idx/meRanT/mm10.refSeqRNA-noPRED.500_C2T

# 3. alignment
merantk t align -t 4 -f testdata/fastq/clean_KHOD_400k_test.fastq \
    -x idx/meRanT/mm10.refSeqRNA-noPRED.500_C2T --id2gene t2g.map \
    -o results -S sample_t --save-multimappers --report-ambiguous --unmapped --mbias-plot

# 4. m5C calling (transcript coordinates; gene names from the ZG tag)
merantk call -p 4 -s results/sample_t_sorted.bam -f testdata/refSeq/mm10.refSeqRNA-noPRED.500.fa \
    --tref --zg -o results/sample_t_m5C.txt --conversion-rate 0.99 --min-base-qual 30 \
    --max-dup 5 --seq-context 5 --fdr 0.05
```

### 4.2 Genome with HISAT2

```bash
merantk gh mkbsidx --fasta testdata/mm10/chr19.fa --index-dir idx/meRanGh -t 8

merantk gh align -t 8 -f testdata/fastq/r1.fastq -r testdata/fastq/r2.fastq \
    --index-dir idx/meRanGh -o results -S sample_gh \
    --save-multimappers --unmapped --bedgraph --mbias-plot --fix-mate-overlap

merantk call -p 8 -s results/sample_gh_sorted.bam -f testdata/mm10/chr19.fa --gref \
    -o results/sample_gh_m5C.txt --conversion-rate 0.99 --min-cov 10 --min-base-qual 30 \
    --seq-context 5 --fdr 0.05 --bed63 --narrow-peak \
    --gene-conv-rate --gtf testdata/mm10/gencode_mm10_chr19.gtf
```

### 4.3 Genome with STAR

```bash
# the annotation (GTF or GFF3) is built into the index; set the tags for GFF3 files
merantk gs mkbsidx --fasta testdata/mm10/chr19.fa --index-dir idx/meRanGs -t 8 \
    --gtf testdata/mm10/ref_GRCm38.p2_top_level_no_prediction_chr19_sort.gff3 \
    --gtf-tag-ept Parent --gtf-tag-epg gene --sjdb-overhang 100

merantk gs align -t 8 -f testdata/fastq/clean_KHOD_400k_test.fastq --index-dir idx/meRanGs \
    -o results -S sample_gs --save-multimappers --unmapped --bedgraph --mbias-plot
```

### 4.4 After calling

```bash
# library size factors from gene counts (e.g. htseq-count / featureCounts tables pasted together)
merantk util size-factors -cf all_counts.txt -cn ctrl1,ctrl2,treat1,treat2

# differential methylation between two conditions with replicates
merantk compare -a ctrl1_m5C.txt,ctrl2_m5C.txt -b treat1_m5C.txt,treat2_m5C.txt \
    --name-a ctrl --name-b treat --size-factors-a 0.95,1.02 --size-factors-b 1.10,0.93 \
    --sig 0.01 --fdr 0.05 -o compare_out

# gene annotation
merantk annotate -t results/sample_gh_m5C.txt -g testdata/mm10/gencode_mm10_chr19.gtf --gtf \
    -f "gene|transcript" -o results/sample_gh_m5C_annotated.txt
```

### 4.5 Choosing parameters from the m-bias plot

The m-bias plot (`--mbias-plot`) shows, for every read position, the fraction of Cs that were not
converted. Positions at the read ends often show elevated values caused by library preparation
artefacts. The plot reports how many bases to ignore at the 5'/3' end (positions above median + 2
MAD). Pass these numbers to `merantk call` with `--fskip5/--fskip3` (mate 1) and
`--rskip5/--rskip3` (mate 2). If reads were trimmed, the original read length is estimated
automatically (see `--read-length` in [8.4](#84-options)).

---

## 5. Aligning to a transcriptome: `merantk t` (meRanT)

### 5.1 `merantk t mkbsidx`

Converts the transcript sequences C→T and builds a Bowtie2 index.

| option | legacy | default | description |
|---|---|---|---|
| `--fasta` | `-fa` | required | Transcript FASTA file(s), comma separated or a glob. |
| `--index-dir` | `-id` | required | Directory for the index. |
| `-t, --threads` | `-t` | 1 | Threads for `bowtie2-build`. |
| `--bowtie2-build` | `-bwt2b` | `bowtie2-build` | Executable. |

The index name, `<index-dir>/<common prefix of the FASTA names>_C2T`, is printed at the end. Use it
with `-x`.

### 5.2 `merantk t id2gene`

Writes the transcript -> gene map `align` needs (below), from a GTF alone: no transcript FASTA is
read, since both the gene and the transcript length (used to break ties between several transcripts
of one gene) come from the GTF's own exon structure. Use this when the transcript FASTA was derived
from a genome + GTF (e.g. with `gffread`); for a RefSeq RNA FASTA named `<accession>_<gene>...`,
`merantk util refseq2gene` works directly from the FASTA headers instead (section 5.1's example).

The transcript FASTA and this GTF must be the same annotation release (e.g. both GENCODE vM27, or
both RefSeq) — their transcript IDs must match exactly, including version suffixes. Mixing sources
(e.g. a RefSeq transcript FASTA with a GENCODE/Ensembl GTF) will leave almost every transcript
without a gene, since nothing in the map will match the FASTA's sequence names.

| option | legacy | default | description |
|---|---|---|---|
| `--gtf` | | required | GTF annotation (the one the transcript FASTA was derived from). |
| `-o, --out` | | required | Output path for the map. |
| `--gene-attribute` | | `gene_id` | GTF attribute used as the gene column, e.g. `gene_name` for symbols. |

```
merantk t id2gene --gtf annotation.gtf --out t2g.map
```

### 5.3 `merantk t align`

Input and output options are shared by all aligners and described in [section 6.3](#63-options-shared-by-all-aligners).
These options are specific to meRanT:

| option | legacy | default | description |
|---|---|---|---|
| `-x, --index` | `-x` | `$BS_BWT2IDX` | Bowtie2 BS index name. |
| `--id2gene` | `-i2g` | required | Transcript to gene map: `transcriptID<TAB>gene<TAB>transcript length` (section 5.2 or `merantk util refseq2gene` builds this). |
| `--mode` | `-m` | `local` | Bowtie2 mode, `end-to-end` or `local`. `end-to-end` cannot soft-clip, so on reads of ~100bp+ a single read-end mismatch (sequencing error, SNP, untrimmed adapter) rejects the whole read; use it only for short reads. |
| `-N`, `-L`, `-D`, `-R` | same | 0, 20, 30, 2 | Bowtie2 seed options. |
| `-I`, `-X` | same | 0, 1000 | Minimum/maximum insert size (paired-end). |
| `--min-score` | `--min-score` | `L,-0.4,-0.4` (end-to-end), `G,20,8` (local) | Bowtie2 score function. |
| `-k` | `-k` | 10 | Alignments reported per read. |
| `-a, --all` | `-a` | off | Report all alignments (slow on large transcriptomes). |
| `-e, --max-edit-dist` | `-e` | 2 | Maximum edit distance (NM). |
| `--max-mm-rate` | `-mmr` | 0.05 | Maximum edit distance / read length. |
| `--unmapped` | `-un` | off | Write unmapped reads. |
| `--report-ambiguous` | `-ra` | off | Write ambiguous alignments to `<name>_ambiguos.txt`. |
| `--bowtie2` | `-bwt2` | `bowtie2` | Executable. |

**Resolving multi mappers.** Alignments that fail the edit distance filters are discarded first.
The remaining alignments of a read are then resolved:

* The best alignment score (AS; for pairs the sum of both mates) wins.
* **MG (multi gene):** an equally good alignment to a transcript of another gene makes the read
  ambiguous. It is dropped, or written to the multi mapper BAM and the ambiguity report.
* **MP (multi position):** an equally good alignment to another position of the same transcript
  also makes the read ambiguous.
* For several transcripts of the same gene, the longest transcript (length column of the map) is
  kept.

Every record carries the gene name as `ZG:Z:<gene>`. `merantk call --zg` reports it.

Single-end forward reads are aligned with `--norc` and reverse reads with `--nofw`. Paired-end
reads are aligned with `--norc --no-mixed --no-discordant`.

---

## 6. Aligning to a genome: `merantk gh` (meRanGh) and `merantk gs` (meRanGs)

Both tools align the converted reads to a C→T and a G→A converted genome at the same time and merge
the two results per read.

* **Orientation filter.**
  * Forward reads / mate 1 must align forward to the C→T genome or in reverse to the G→A genome.
  * Reverse reads / mate 2 must do the opposite.
  * Alignments in the wrong orientation are counted as *filtered with wrong direction*.
* **Pairs** must be concordant: same chromosome, opposite orientations and the expected order of
  the mates. `--dovetail` allows mates that extend past each other. Discordant pairs are counted
  separately. If only one mate of a pair passes the filters, it is reported as a single read.
* **Unique vs. multi mappers.**
  * Alignments to one genome only: the read is unique if there is exactly one alignment.
  * One alignment on each genome: the higher alignment score wins. A tie makes it a multi mapper.
  * One alignment on one genome, several on the other: the read is unique only if the single
    alignment scores strictly better than all others. Otherwise all alignments that score at least
    as well, plus the single one, are reported as multi mappers.
  * Several alignments on both genomes: multi mapper.
* **Output records** contain the tags `AS NM MD NH HI YG YR` in this order:
  * `NH` is the number of reported alignments and `HI` the index of this alignment. The secondary
    flag (0x100) is set for HI > 1.
  * `YG:Z:C2T|G2A` is the genome and `YR:Z:C2T|G2A` the read conversion.

### 6.1 `merantk gh` (HISAT2)

`mkbsidx`:

| option | legacy | default | description |
|---|---|---|---|
| `--fasta` | `-fa` | required | Genome FASTA file(s). |
| `--index-dir` | `-id` | required | Index directory. Creates `C2T/meRanGh_C2T*` and `G2A/meRanGh_G2A*`. |
| `-t, --threads` | `-t` | 1 | Threads. The two indexes are built in parallel with t/2 threads each. |
| `--hisat2-build` | `-hs2b` | `hisat2-build` | Executable. |

`align` options specific to HISAT2:

| option | legacy | default | description |
|---|---|---|---|
| `--index-dir` | `-id` | `$BS_HISAT2_IDX` | meRanGh index directory. |
| `--gtf` | `-GTF` | – | GTF with known splice sites. They are extracted and passed with `--known-splicesite-infile`. |
| `-e, --max-edit-dist` | `-e` | 10 | Maximum edit distance (NM). |
| `--max-mm-rate` | `-mmr` | 0.05 | Maximum mismatches (XM) / aligned length. |
| `--unmapped` | `-un` | off | Write unmapped reads. |
| `--hisat2` | `-hisat2` | `hisat2` | Executable. |
| `--hisat2-opt NAME[=VALUE]` | `--hisat2_NAME [VALUE]` | – | Extra HISAT2 option (repeatable), e.g. `--hisat2-opt score-min=L,0,-0.2`, `--hisat2-opt no-spliced-alignment`. Supported names: `trim5 trim3 n-ceil ignore-quals nofw norc pen-cansplice pen-noncansplice pen-canintronlen pen-noncanintronlen min-intronlen max-intronlen novel-splicesite-outfile novel-splicesite-infile no-temp-splicesite no-spliced-alignment transcriptome-mapping-only remove-chrname add-chrname omit-sec-seq offrate ma mp sp np rdg rfg score-min k minins maxins met-file`. |

HISAT2 always runs with `--reorder --quiet` and the right `--rna-strandness` (`F`, `R` or
`FR --fr`). Paired-end runs add `--no-mixed`, and `--no-discordant` unless `--dovetail` is given.

> HISAT2 learns splice sites while aligning. Its results therefore depend slightly on the number
> of threads. Use the same `-t` when runs must be exactly reproducible.

### 6.2 `merantk gs` (STAR)

`mkbsidx`:

| option | legacy | default | description |
|---|---|---|---|
| `--fasta` | `-fa` | required | Genome FASTA file(s). |
| `--index-dir` | `-id` | required | Index directory. Creates `C2T/` and `G2A/` STAR genomes. |
| `--gtf` | `-GTF` | – | GTF/GFF3 annotation for splice junctions (recommended). |
| `--gtf-tag-ept` | `-GTFtagEPT` | `transcript_id` | Exon parent transcript tag (`Parent` for GFF3). |
| `--gtf-tag-epg` | `-GTFtagEPG` | `gene_id` | Exon parent gene tag (`gene` for NCBI GFF3). |
| `--sjdb-overhang` | `-sjO` | 100 | Maximum read length - 1. |
| `--limit-genome-generate-ram` | `-star_limitGenomeGenerateRAM` | 31000000000 | RAM limit in bytes **per STAR index**: the C2T and G2A indexes are built at the same time, so about twice this amount of RAM is needed. |
| `-t, --threads` | `-t` | 1 | Threads (t/2 per genome). |
| `--star` | `-star` | `STAR` | Executable. |

`align` options specific to STAR:

| option | legacy | default | description |
|---|---|---|---|
| `--index-dir` | `-id` | `$BS_STAR_IDX` | meRanGs index directory. |
| `-x, --index-c2t` / `-y, --index-g2a` | `-x` / `-y` | `<index-dir>/C2T`, `<index-dir>/G2A` | Use these STAR genomes directly. |
| `--gtf`, `--gtf-tag-ept`, `--gtf-tag-epg`, `--sjdb-overhang` | `-GTF`, `-GTFtagEPT`, `-GTFtagEPG`, `-sjO` | – | Insert junctions on the fly (needs `genomeLoad NoSharedMemory`). The overhang of the index is used if it differs. |
| `--dovetail-max-bases` | `-dtmb` | 20 | Maximum protrusion of dovetailing mates (`alignEndsProtrude`). |
| `--unmapped` | `-un` | off | Write unmapped reads. |
| `--star` | `-star` | `STAR` | Executable. |
| `--star-opt NAME=VALUE` | `--star_NAME VALUE` | – | Override or add any STAR parameter (repeatable). Separate multiple values with spaces: `--star-opt "outSJfilterOverhangMin=30 12 12 12"`. |

meRanGs passes these STAR defaults. All of them can be changed with `--star-opt`:

```
genomeLoad NoSharedMemory            outFilterMultimapNmax 10           alignEndsType Local
outSAMprimaryFlag AllBestScore       outFilterMultimapScoreRange 1      alignSoftClipAtReferenceEnds Yes
outFilterType Normal                 outFilterScoreMinOverLread 0.9     alignIntronMin 21
outFilterIntronMotifs RemoveNoncanonicalUnannotated                     alignSJoverhangMin 5
outFilterMatchNminOverLread 0.9      outFilterMismatchNmax 2            alignSJDBoverhangMin 3
outFilterMismatchNoverLmax 0.05      outFilterMismatchNoverReadLmax 0.1 sjdbScore 2
outSJfilterCountUniqueMin 3 1 1 1    outSJfilterOverhangMin 25 12 12 12 limitIObufferSize 30000000 50000000
```

These are fixed: `--outStd SAM --outSAMunmapped Within KeepPairs
--outSAMattributes NH HI AS nM NM MD`. `--alignEndsProtrude 0` is added for STAR ≥ 2.5.2 unless
`--dovetail` is given.

For short reads, you will often want to lower `outFilterScoreMinOverLread` and
`outFilterMatchNminOverLread`, e.g. to 0.4 for paired-end runs.

### 6.3 Options shared by all aligners

| option | legacy | default | description |
|---|---|---|---|
| `-f, --fastq-fwd` | `-f` | – | Forward / mate 1 FASTQ file(s), comma separated, may be gzipped. |
| `-r, --fastq-rev` | `-r` | – | Reverse / mate 2 FASTQ file(s). With `-f`: paired-end. Alone: reverse single-end reads. |
| `--strandedness` | `-strandedness`, `-lib` | `auto` | Strandedness of the `-f` (mate 1) reads: `forward`, `reverse` or `auto`. See [6.4](#64-library-strandedness). |
| `--first N` | `-fn` | all | Use only the first N reads of each file (e.g. for tests). |
| `--qs-offset` | `-qso` | auto | Quality encoding, 33 or 64. Detected from the first reads if not given. |
| `--illumina-qc` | `-iqc` | off | Skip reads flagged as filtered in Illumina headers (`1:Y:...`). |
| `--force-dir` | `-fDir` | off | Skip reads whose base composition suggests the wrong bisulfite direction. |
| `-o, --out-dir` | `-o` | directory of `-S` | Output directory. |
| `-S, --sam` | `-S` | `<tool>` | Output base name. Alignments go to `<name>_sorted.bam`; other outputs are named after it. A `.sam`/`.bam` suffix is removed, so meRanTK 1.x command lines keep working. |
| `--save-multimappers` | `-MM` | off | Write multi mappers to `<name>_multimappers_sorted.bam`. Otherwise they are written to the main BAM. |
| `--unal-dir` | `-ud` | output dir | Directory for unmapped reads and the ambiguity report. |
| `--no-bam`, `--delete-sam` | `-ob`, `-ds` | – | Accepted for compatibility and ignored (with a warning): no SAM file is written. |
| `--mbias-plot` | `-mbp` | off | Create m-bias plots and tables. |
| `--mbias-qs` | `-mbQS` | 30 | Base quality for the "HQ" m-bias line. |
| `--fix-mate-overlap` | `-fmo` | off | Clip the overlapping part of the two mates (half from each), so that overlapping bases are not counted twice. Updates CIGAR, POS, MD and NM. Cannot be combined with `--dovetail`. |
| `--hard-clip-overlap` | `-hcmo` | off | Hard clip instead of soft clip (removes the bases from SEQ/QUAL). |
| `--bedgraph` | `-bg` | off | (gh, gs) Write a coverage bedGraph of the unique alignments. |
| `--min-bg-cov` | `-mbgc` | 1 | (gh, gs) Minimum coverage written to the bedGraph. |
| `--bg-scale` | `-bgs` | none | (gh, gs) `log2` or `log10` scaling of the bedGraph values. |
| `--dovetail` | `-dt` | off | (gh, gs) Allow dovetailing / overhanging mates. |
| `-t, --threads` | `-t` | 1 | Threads. Genome aligners give t/2 to each of the two aligner processes. |
| `--workers` | – | auto | Processes that post-process the alignments (1 for t < 4, else t/4). |
| `--tmp-dir` | `-tmp` | output dir | Directory for temporary files (named pipes for the converted reads, samtools sort chunks). |

---

### 6.4 Library strandedness

meRanTK needs to know which reads come from the RNA strand (the *sense* reads). Sense reads are
converted C→T and aligned as forward reads. Their complements are converted G→A and aligned as
reverse reads.

| library type | examples | mate 1 / single-end reads | `--strandedness` |
|---|---|---|---|
| forward stranded | directional RNA-BSseq protocols, Illumina "FR" / ligation based kits | RNA strand | `forward` |
| reverse stranded | dUTP based kits (e.g. TruSeq stranded, "RF") | complementary strand | `reverse` |

With the default `auto`, meRanTK decides from the reads themselves:

* After bisulfite conversion, reads from the RNA strand contain almost no C, and reads from the
  complementary strand contain almost no G.
* meRanTK computes C/(C+G) over the first 100,000 mate 1 (single-end) reads.
  * Below 0.3: forward stranded.
  * Above 0.7: reverse stranded.
  * In between: the run stops with an error. Such data is unstranded or not bisulfite converted;
    use `--strandedness forward|reverse` to override.
* For paired-end data, mate 2 is checked as well, and a warning is printed if it does not look
  like the complementary strand.

The result is printed, for example:

```
Library strandedness inferred from 49928 mate 1 reads: C/(C+G) = 0.999 -> reverse stranded (mate 2: C/(C+G) = 0.003)
Reverse stranded library: mate 2 reads are aligned as forward (C->T) reads, mate 1 reads as reverse (G->A) reads
```

What happens for reverse stranded libraries:

* **Paired-end:** the two mates swap roles. The mate 2 reads (RNA strand) are aligned as forward
  reads and appear as *first in pair* (flag 0x40) in the BAM file; the mate 1 reads become *second
  in pair*. The m-bias plot `_m-bias_fwd` and `merantk call --fskip5/--fskip3` therefore refer to
  the RNA strand reads, i.e. to the original mate 2.
* **Single-end:** the reads are aligned as reverse reads (G→A), exactly as if they had been given
  with `-r`.

The reads are never modified (no reverse complementing), so read ends, base qualities and m-bias
positions stay as sequenced.

The orientation is stored in the BAM header and picked up by `merantk call --read-dir auto`
(default), so no further option is needed downstream:

```
@CO	meRanTK:read_dir=rf	strandedness=reverse	library=single
```

Checks on the test data, simulating reverse stranded libraries:

* Paired-end, with R1/R2 swapped: identical mapping statistics and identical m5C calls.
* Single-end, with reads reverse complemented: identical m5C calls. HISAT2 aligned 5 more reads,
  because the reads are aligned in the other direction.

## 7. Output of the aligners

For `-o out -S sample`:

| file | content |
|---|---|
| `out/sample_sorted.bam` + `.bai` | Coordinate sorted, indexed BAM with the unique alignments, and the multi mappers too unless `--save-multimappers` is given. The header has all `@SQ` lines of the reference and `@PG` lines for the aligner, meRanTK (with the command line) and samtools. This is the input for `merantk call`. |
| `out/sample_multimappers_sorted.bam` + `.bai` | Multi mappers (`--save-multimappers`). |
| `out/<fastq name>_unmapped.fastq[.gz]` | Unmapped and filtered reads, one file per input file (`--unmapped`). Gzipped if the input was. |
| `out/sample_ambiguos.txt` | (meRanT, `--report-ambiguous`) `MG read transcript gene best_gene` or `MP read transcript pos best_pos gene`. |
| `out/sample.bg` | (gh, gs, `--bedgraph`) bedGraph: `chrom start end coverage`, 0-based half-open. |
| `out/sample_m-bias_fwd.png/.txt`, `..._rev.png/.txt` | m-bias plot and table (`--mbias-plot`). The table columns are position, reads, C count, high-quality C count, ratio and high-quality ratio. Forward = mate 1 / forward reads, reverse = mate 2 / reverse reads. |

All alignment output is compressed BAM. meRanTK 2 never writes SAM files; use
`samtools view out/sample_sorted.bam` to look at the records.

In all records, SEQ holds the **original, unconverted** read. QUAL is passed through from the
aligner.

**Alignment summary.** At the end of each run a summary is printed to stderr and written to
`out/sample_stats.tsv` (columns `section`, `metric`, `value`, `percent`; easy to load into R/pandas
or MultiQC custom content). Counts are per **read pair** for paired-end data and per read for
single-end data, and every read (pair) has exactly one outcome, so the alignment section adds up
to 100%. Example (meRanGs, paired-end):

```
Input
  read pairs in input                               100,000
    filtered: Illumina QC flag                        1,031  (  1.03%)
  read pairs aligned                                 98,969  ( 98.97%)
  library:                                       paired-end, reverse stranded (inferred, C/(C+G) of mate 1 reads 0.990)
  forward (C->T) reads:                          mate 2 (RNA strand)

Alignment (read pairs, % of read pairs aligned)
  uniquely aligned                                   77,690  ( 78.50%)
    both mates                                       77,690  ( 78.50%)
    one mate only (other mate filtered)                   0  (  0.00%)
    RNA from + strand (C2T genome)                   39,013  ( 39.42%)
    RNA from - strand (G2A genome)                   38,677  ( 39.08%)
    spliced                                              71  (  0.07%)
  multi-mapping (equally good alignments)             2,067  (  2.09%)
  not aligned                                        19,152  ( 19.35%)
  all alignments rejected by filters                     60  (  0.06%)

Rejected alignments
  wrong orientation for the genome strand                 0
  discordant mates                                      128

Unique alignments (records)
  alignment records                                 155,380
  aligned bases                                  14,173,566
  mismatch + indel rate (NM / aligned bases, %)       0.515
  soft clipped bases (% of read bases)                8.781
  pairs with mate overlap clipped                    25,850
```

* *uniquely aligned*: written to `sample_sorted.bam`; *multi-mapping*: written to the multi mapper
  BAM (`--save-multimappers`) or kept in the main BAM; *not aligned*: no alignment from the
  aligner; *rejected by filters*: the aligner found alignments, but all failed the orientation,
  pairing or mismatch checks (these reads go to the unmapped files with `--unmapped`).
* *RNA from + / - strand* tells which genome strand the RNA came from (C2T or G2A converted
  genome). Roughly equal numbers are expected for genome-wide data.
* The mismatch rate uses the NM tag of the alignment against the converted genome, so bisulfite
  conversions are not counted as mismatches; high values point to quality or adapter problems,
  high soft clipping to untrimmed adapters.
* meRanT reports genes instead of strands: *unique transcript*, *several transcripts of the gene*
  and the ambiguous classes (*several genes*, *several positions in a transcript*).
* **Plots:** `out/sample_stats.png` shows the outcome per read (pair), the properties of the
  unique alignments and the distribution of mismatches + indels (NM) per unique alignment record.
  The numbers are in `out/sample_hist.tsv` (columns `histogram`, `x`, `y`; histograms `outcome`,
  `unique`, `nm_per_alignment`). `--no-plots` skips the PNG.

---

## 8. Calling m5C sites: `merantk call` (meRanCall)

### 8.1 What is counted

The reads of a region are collected from the BAM file (unmapped, secondary, QC-failed and
duplicate-flagged records are skipped). At each reference position the following filters are
applied, in this order:

1. Bases inside a deletion or intron, and bases directly followed by an insertion or deletion, are
   ignored.
2. Bases below `--min-base-qual` are ignored.
3. **Overlapping mates** are counted once. The first mate in BAM order counts, unless the other
   mate has a strictly higher base quality.
4. **Duplicates:** with `--max-dup N`, at most N reads with the same start, CIGAR and flag count
   per position.
5. **Read ends:** bases within `--fskip5/--fskip3` (mate 1 / single-end) or `--rskip5/--rskip3`
   (mate 2) of the read ends are ignored. The 3' value is reduced by the number of bases already
   trimmed: the original read length of the mate minus the actual read length. The original length
   comes from `--read-length` or, by default, is estimated from the BAM file (see below).
6. Bases where the read or the reference shows N are ignored.
7. **Strand:**
   * `--gref`: the strand follows from the read orientation and mate number. With
     `--read-dir fr`, mate 1 / single-end reads are the RNA strand; with `rf`, the reverse. The
     default `auto` takes the value the meRanTK 2 aligners stored in the BAM header after
     handling `--strandedness`, and `fr` otherwise. The base of minus strand reads is
     complemented.
   * `--tref`: everything is on the + strand.
8. **C cutoff:** reads with more than `--c-cutoff` Cs (Gs on the minus strand) anywhere in the
   read are treated as unconverted and ignored. They still count for the signal-to-noise ratio.
   The following optional filters (all off by default, results unchanged) judge the conversion of
   a read on the **reference Cs** it covers instead of all Cs of the read:
   * `--c-count ref`: `--c-cutoff` counts only unconverted reference Cs (read C on reference C,
     aligned bases of sufficient quality). Mismatches, SNPs and soft clipped bases no longer make
     a well converted read look unconverted (on a test data set the reads skipped for the cutoff
     dropped from 0.56% to 0.08%).
   * `--read-nonconv-alpha A`: a read is ignored if its number of unconverted reference Cs is
     significantly high (binomial test at level A, e.g. 0.001) for the number of reference Cs the
     read covers, given the global per-read non-conversion rate. The rate is estimated from a
     sample of 20,000 reads (`--nonconv-rate` sets it). A read covering 4 reference Cs is dropped
     at 3 unconverted Cs, one covering 30 Cs at 5, one covering 100 at 9 (rate 0.02, A = 0.001),
     i.e. the allowance adapts to the read and to the sample and replaces `--c-cutoff`.
   * `--c-cluster N:W`: reads with N unconverted Cs within W reference bases are ignored. Runs of
     unconverted Cs are typical for structured RNA that resists bisulfite conversion, while true
     m5C sites are isolated.

   Neighbouring regions of the parallel processing give a read crossing the region edge the same
   verdict, because the reference Cs of the whole read are used.

**Local non-conversion background (`--local-bg W`).** Structured regions resist conversion in
patches, so the conversion rate of the gene is a poor background for a site inside such a patch.
With `--local-bg W` meRanCall counts, for every candidate site, the unconverted and the converted
reference Cs within W bases around the site (the site itself excluded, at least `--local-bg-min`
observations, strand specific). If this local non-conversion rate is higher than that of the gene
(or the global rate), it is used instead in the tests: `p-value_mState` and `p-value_mRate`
then ask whether the site is methylated *relative to its neighbourhood*. The column `CR` shows the
conversion rate used; the extra last column `localNC` shows the local non-conversion rate (empty
when the window had too few observations). The summary counts the sites for which the local
background was higher. With `--fisher` such a site is tested against the window's observed counts,
so a small window weighs less than a gene with many observations.

**Original read length (`--read-length auto`).** The BAM file does not record how long the reads
were before trimming. meRanCall estimates it as the longest read (sequence plus hard clipped bases)
among the first 200,000 primary alignments, separately for mate 1 and mate 2, and prints the result:

```
Original read lengths estimated from the BAM file: mate 1 151, mate 2 141
```

The estimate is only made when a 3' skip (`--fskip3`/`--rskip3`) is set. It is exact as long as at
least some reads kept their full length, which is normal after adapter or quality trimming. Give
the length explicitly (`--read-length 150` or `--read-length 151,141`) when:

* all reads were trimmed by a fixed number of bases, or
* the references are shorter than the reads, e.g. tRNAs, so full length reads cannot align.

In both cases the estimate comes out too short. The 3' skip is then corrected less, so a few more
bases are ignored than necessary; biased bases are never counted.

### 8.2 How a site is classified

A position on a strand is evaluated if:

* total coverage ≥ `--min-cov`,
* number of Cs (Gs in Aza mode) ≥ `--min-c`, and
* the signal to noise ratio (reads after / before the C cutoff) is > `--snr`.

Then:

| reference base | methylation rate | state |
|---|---|---|
| C | C / (C + T); the mutation rate is the fraction of other bases | **M** if the rate ≥ `--min-meth-rate`; **V** (variant, only with `--report-unmethylated`) if the mutation rate ≥ `--min-mut-rate` and the methylation rate is low |
| not C/T (A, G) | C / (C + T) of the reads that show C or T | **MV** (methylated variant) if the C/T fraction ≥ `--min-mut-rate` and the rate ≥ `--min-meth-rate`; **UV** otherwise (only with `--report-unmethylated`) |
| T | C / total | **MV** if the rate ≥ `--min-meth-rate` and #C ≥ `--min-cov`/2 |

In **Aza-IP mode** (`--aza`) the signal is C→G: the methylation count is G and the conversion
count is C.

### 8.3 Statistics

For M and MV sites:

* **95% confidence interval:** Wilson score interval of the methylation rate.
* **`p-value_mState`**, the probability that the observed Cs are only unconverted Cs:
  * With `--conversion-rate CR`: binomial test P(X ≥ C) for X ~ Bin(coverage, 1-CR).
    `--legacy-binom` uses P(X > C), as meRanTK 1.x did.
  * With `--fisher`, Fisher's exact test of the site's unconverted and converted Cs instead:
    * against the observed counts of the background where it is per site: the gene's (or the
      intergenic) Cs with `--gene-conv-rate`, the site's own counts excluded, or the window's Cs
      where `--local-bg` replaced it;
    * against the expected counts floor(coverage · (1-CR)) and coverage minus that for the global
      `--conversion-rate`, as meRanTK 1.x did for every site. The expected row rounds a background
      below 1/coverage to 0 unconverted Cs and, holding only `coverage` observations, is less
      powerful than a test against a well estimated background.
    * **Set `--min-c` with `--gene-conv-rate --fisher`.** The 1.x expected row acted as a hidden
      evidence threshold: with a background that rounds to 0, a site needs about 8 unconverted Cs to
      reach FDR 0.01. Against a gene's observed counts (per mille non-conversion, thousands of
      observations) 3 Cs in 20 reads are already highly significant, so `--min-c` becomes the
      effective evidence threshold. Non-conversion clusters in patches, so the per-site binomial
      background is optimistic for sites with few Cs. On two real samples (HeLa, mouse ESC; FDR 0.01)
      `--min-c 3` gave 3,177 and 3,303 calls instead of 669 and 1,172 with the 1.x test, and the extra
      sites (median 4 Cs) were confirmed by an independent ultrafast-bisulfite HeLa data set at 29%
      against 77%. `--min-c 8` kept every 1.x call and gave 841 and 1,310 calls (72% confirmed).
  * Without a conversion rate: Fisher's exact test against the expected base calling error
    (10^(-Q/10) · 0.25 at Q = `--min-base-qual`).
* **`p-value_mRate`** (Barturen et al. 2013): the probability that the true methylation rate is
  within `--error-interval` of the observed rate, given the conversion rate.
* **`score`** = #C × lower CI × -log10(p-value_mState), with p floored at 1e-20. Without a
  conversion rate: #C × lower CI × 10.
* **`--gene-conv-rate --gtf genes.gtf`:** the conversion rate of each gene (`gene` features of the
  GTF) is estimated from all covered reference Cs of the gene on its strand, as 1 - ΣC / Σ(C+T).
  It replaces the global rate. Sites outside genes use the intergenic rate. The column CR reports
  the rate used. **`--gene-conv-rate --zg`** (no `--gtf` needed) does the same from the gene each
  read was aligned to (the ZG tag, meRanT/transcriptome alignments) instead of a GTF position
  lookup; reads with no ZG tag (or `--tref` alignments without `--zg`) count as intergenic.
* **`--fdr F`:** Benjamini-Hochberg control over all tested sites, using p-value_mState, or
  p-value_mRate with `--fdr-rate`. The significant sites are written to `<out>_FDR_<F>.txt` (and
  BED files).

**Estimating the conversion rate from spike-in controls:**

```bash
merantk call -s sample_sorted.bam -f ref.fa --tref --calc-conv-rate \
    --control-seq-id spikeIn1 --control-seq-id spikeIn2
```

This prints only the summary. "Total C to T conversion rate estimated" is the rate to pass as
`--conversion-rate`.

### 8.4 Options

| option | legacy | default | description |
|---|---|---|---|
| `-s, --bam` | `-s/-sam/-bam` | required | Coordinate sorted BAM, indexed automatically if needed. SAM files from meRanTK 1.x are accepted and converted once into `<name>_sorted.bam`. Sequences without mapped reads are skipped. |
| `-f, --fasta` | `-f` | required | Reference FASTA used for the alignment (not converted). A `.fai` index is created if missing. |
| `-o, --out` | `-o` | required | Result file. |
| `--gref` / `--tref` | `-gref` / `-tref` | one required | Genome or transcriptome alignments. |
| `-p, --procs` | `-p` | 1 | Worker processes. |
| `--regions` | `-bi` | – | Only call sites inside these BED regions. |
| `--chr-prefix` | `-cpf` | – | Prefix added to BED chromosome names. |
| `--region-size` | – | 2000000 | Size of the work units processed in parallel. |
| `--exclude-seq-id` | `-exSeqID` | – | Skip this sequence (repeatable). |
| `--fskip5`, `--fskip3`, `--rskip5`, `--rskip3` | `-fs5 -fs3 -rs5 -rs3` | 0 | Bases ignored at read ends. |
| `--read-length` | `-rl` | `auto` | Original (untrimmed) read length, used to reduce the 3' skip by the bases already trimmed. `auto`: estimated per mate from the BAM file. `N`: both mates. `N1,N2`: mate 1 and mate 2. |
| `--read-dir` | `-rd` | `auto` | Read orientation, `fr` or `rf`. `auto`: from the meRanTK 2 BAM header (`@CO meRanTK:read_dir=...`), else `fr`. |
| `--qs-offset` | `-qso` | 33 | 33 or 64. |
| `--min-base-qual` | `-mBQ` | 30 | Minimum base quality. |
| `--min-cov` | `-mcov` | 20 | Minimum coverage. |
| `--min-c` | `-mc` | 3 | Minimum number of Cs. |
| `--min-meth-rate` | `-mr` | 0.2 | Minimum methylation rate. |
| `--min-mut-rate` | `-mutR` | 0.8 | Minimum mutation rate for variant states. |
| `--snr` | `-snr` | 0.9 | Minimum signal to noise ratio. |
| `--c-cutoff` | `-Cco` | 3 | Maximum Cs per read. |
| `--c-count` | – | `read` | `read`: Cs of the read; `ref`: unconverted reference Cs the read covers. |
| `--read-nonconv-alpha`, `--nonconv-rate` | – | off | Per-read binomial non-conversion test (replaces `--c-cutoff`); the rate is estimated if not given. |
| `--c-cluster` | – | off | Ignore reads with N unconverted Cs within W bases (`N:W`). |
| `--local-bg`, `--local-bg-min` | – | off, 20 | Local non-conversion background: window (+-bases) and minimum C+T observations. |
| `--max-dup` | `-md` | 0 (off) | Maximum duplicates per position. |
| `--conversion-rate` | `-cr` | – | Global conversion rate (0 < CR ≤ 1). |
| `--gene-conv-rate`, `--gtf` | `-gcr`, `-gtf` | off | Gene-specific conversion rates (`--gtf`, or `--zg` without a GTF). |
| `--calc-conv-rate`, `--control-seq-id` | `-ccr`, `-cSeqID` | off | Estimate the conversion rate from control sequences. |
| `--error-interval` | `-ei` | 0 | Error interval for p-value_mRate. |
| `--fisher` | `-fet` | off | Fisher's exact test for p-value_mState. |
| `--legacy-binom` | – | off | Binomial P(X > k), as in meRanTK 1.x. |
| `--fdr` | `-fdr` | off | FDR level. |
| `--fdr-rate` | `-fdrRate` | off | Use p-value_mRate for the FDR. |
| `--aza` | `-aza` | off | Aza-IP mode. |
| `--report-unmethylated` | `-rUP` | off | Also report V/UV sites. |
| `--seq-context` | `-sc` | 0 | Flanking bases shown in `seqContext`. |
| `--zg` | `-zg` | off | Gene name from the ZG tag (meRanT alignments). |
| `--bed63` | `-bed63` | off | BED6+3 output (genome only). |
| `--narrow-peak` | `-np` | off | narrowPeak output (genome only). |

### 8.5 Output

**Result table** (tab separated, header line starting with `#`, sorted by sequence, position and
strand):

| column | description |
|---|---|
| SeqID, refPos, refStrand | Position (1-based) and strand. |
| refBase | Reference base on that strand. |
| cov | Reads counted at the position. |
| C_count | Unconverted Cs (Gs in Aza mode). |
| methRate | Methylation rate (see 8.2). |
| mut_count, mutRate | Reads with other bases and their fraction (-1 for reference T). |
| CR | Conversion rate used for the statistics. |
| SNR | Signal to noise ratio. |
| CalledBase, CB_count | Most frequent base(s) and its count. |
| state | M, MV, V or UV. |
| 95_CI_lower, 95_CI_upper | Wilson 95% confidence interval of methRate. |
| p-value_mState, p-value_mRate | See 8.3 (`NaN` if not computed). |
| score | Methylation score. |
| seqContext | Reference sequence ± `--seq-context` bases, centre in upper case. |
| geneName | ZG tag (with `--zg`), else `-`. |
| candidateName | `m5C_<n>` |

* **FDR file** `<out>_FDR_<F>.txt`: the same columns plus `p-value_mState_adj` (or
  `p-value_mRate_adj`) after p-value_mRate, sorted by p-value.
* **`<out>.bed` (BED6+3):** chrom, start (0-based), end, name, score (min(1000, 10 × score)),
  strand, methylation rate in %, -log10(p-value_mState) (-1 if unavailable), -1, 0.
* **`<out>_narrowPeak.bed`:** chrom, start, end, name, score, strand, methylation rate,
  -log10(p), -log10(adjusted p) (FDR files only, else -1), 0.
* **Summary** on stdout and in `<out>_stats.tsv` (section, metric, value, percent):
  * *Input:* alignment records, alignments evaluated, reads skipped by the C cutoff (a high
    fraction means poorly converted reads), duplicates.
  * *Aligned bases:* where the bases of the called regions went: low base quality, mate overlap
    (each overlapping base is counted once, from the mate with the better quality), duplicates,
    read end skipping, reads above the C cutoff, and the bases that were counted.
  * *Reference Cs:* Cs covered by at least one read and by `--min-cov` reads, Cs that passed all
    site filters, median coverage.
  * *Conversion:* C->T conversion rate over all covered Cs and over the analysed Cs, the rate
    used for the tests and, with `--gene-conv-rate`, the distribution of the gene conversion
    rates (genes with at least 100 C+T observations) and the intergenic rate.
  * *Calls:* candidate sites by state, sites significant at the FDR, median methylation rate and
    coverage of the M sites.

  Example (98 M read pairs, mouse):

  ```
  Aligned bases in called regions (% of examined)
    examined                                                15,197,370,729
      base quality < 30                                        283,132,079  (  1.86%)
      mate overlap (counted once, from the better mate)      6,936,025,428  ( 45.64%)
      duplicate reads                                          394,413,498  (  2.60%)
      reads above the C cutoff                                  26,043,540  (  0.17%)
      counted                                                7,557,756,184  ( 49.73%)

  Conversion (C->T)
    conversion rate, all covered Cs                                  0.999
    conversion rate, analyzed Cs                                     0.997
    genes with >= 100 C+T observations                              24,069
      gene conversion rate, median                                   0.999
      gene conversion rate, 5th percentile                           0.996
  ```

* **Summary plots** `<out>_stats.png` (unless `--no-plots`): the fate of the examined bases, the
  coverage of the reference Cs (share of covered Cs with at least a given coverage, `--min-cov`
  marked), the gene conversion rates (with `--gene-conv-rate`) and the methylation rates of the M
  sites (all and FDR significant). The numbers behind the plots are in `<out>_hist.tsv`
  (columns `histogram`, `x`, `y`; histograms `bases`, `c_coverage`, `gene_conversion_rate`,
  `m_sites_meth_rate`, `m_sites_meth_rate_fdr`).

* **`<result>_gene_cr.tsv`** (with `--gene-conv-rate`): the conversion rate of every gene (columns
  `gene`, `C`, `C+T`, `conversion_rate`) and of the Cs outside of genes (`*intergenic*`). It is used
  to give other runs the same background (below).

### 8.6 Counting at given sites: `--counts-only`

For the joint analysis of replicates (section 9.1), every sample is counted at the **union** of the
sites called in any sample, so that a site that missed a threshold in one sample is a (small) count and
not a missing value:

```bash
# sites of all samples: SeqID, position, strand (the first three columns of the call tables)
cat s1.txt s2.txt s3.txt | grep -v '^#' | cut -f1-3 | sort -u > union_sites.txt
merantk call -f genome.fa -s s1.bam --gref --gtf genes.gtf --gene-conv-rate --gene-cr-table s1_gene_cr.tsv \
   --sites union_sites.txt --counts-only -o s1.counts.txt -p 8      # same filter options as the call
```

The read and base filters are those of the call. The output has one line per site, also for
sites without reads: `SeqID`, `refPos`, `refStrand`, `refBase`, `cov` (counted bases), `C_count`
(unconverted), `conv_count` (converted: T, or G in Aza mode), `coverage` (C + converted), `CR` (the
conversion rate the call would use: the gene rate from `--gene-cr-table` or `--conversion-rate`, lowered
by the local non-conversion rate with `--local-bg`), `localNC` and `geneName`. Sites outside of the
sequences are ignored with a warning.

---

## 9. Comparing conditions: `merantk compare` (meRanCompare)

Input: meRanCall result files of two conditions. Each condition can have several replicates.

* **Sites in one condition only** are written to `uniq_<A>.txt/.bed` (or `uniq_<B>`) if they are
  found in at least `--min-rep` replicates.
* **Sites in both conditions** are tested:
  * **Replicates:** Cochran-Mantel-Haenszel test over the per-replicate 2×2 tables
    (C vs. T, A vs. B).
  * **One file per condition:** Fisher's exact test (`--min-rep` is then 1).
* **Reporting:** sites with p < `--sig` and |log2 fold change| ≥ log2(`--min-fc`) are written to
  `intersect_<A>_<B>.txt/.bed`. The Benjamini-Hochberg controlled sites go to
  `intersect_<A>_<B>_FDR_<fdr>.txt/.bed`.
  * The fold change is the ratio of the mean methylation rates.
  * In Aza mode it is the ratio of the normalised mean coverage (IP/control). Use size factors in
    this mode.

| option | legacy | default | description |
|---|---|---|---|
| `-a, --files-a` | `-fa` | required | Result files of condition A (comma separated). |
| `-b, --files-b` | `-fb` | required | Result files of condition B. |
| `--name-a`, `--name-b` | `-na`, `-nb` | conditionA/B | Names used in file names. |
| `--size-factors-a`, `--size-factors-b` | `-sfa`, `-sfb` | – | Library size factors, one per file (see `util size-factors`). |
| `--min-rep` | `-mr` | 2 | Minimum number of replicates. |
| `--min-fc` | `-fc` | – | Minimum fold change. |
| `--sig` | `-s` | 0.01 | p-value threshold. |
| `--fdr` | `-fdr` | 0.05 | FDR level. |
| `--aza` | `-aza` | off | Aza-IP mode. |
| `-o, --out-dir` | – | `.` | Output directory. |

**Output columns.**

* **With replicates**, per condition:
  * mean coverage, mean C count and their normalised values (`NaN` without size factors)
  * mean methylation rate, its SEM and population SD
  * p-value_mState and p-value_mRate combined with Fisher's method
  * number of replicates
* **Without replicates:** the values of the single file.
* **Intersect files** also contain the test p-value (after the name), the columns of A, the
  columns of B and `log2(mRate-FC)` (`log2(IP/CTRL)` in Aza mode). The FDR file adds
  `adjusted p-val` after the p-value.


### 9.0 The complete comparison (`compare_<A>_vs_<B>.*`)

Besides the meRanCompare files (unchanged), `merantk compare` writes a table with **every site of the
union of the call tables**, tested, with effect sizes, a summary and a figure:

```bash
# counts of every sample at the union of the sites (merantk call --sites union.txt --counts-only), same order as -a / -b
merantk compare -a a1.txt,a2.txt -b b1.txt,b2.txt --counts-a a1.cnt,a2.cnt --counts-b b1.cnt,b2.cnt \
        --gtf gencode.gtf -o cmp/
```

* **Site classes.** `shared` (called in both conditions), `gained_in_A/B` (called in one condition,
  covered with at least `--min-cov` reads in at least `--min-rep` samples of the other, but not called),
  `uncovered_in_A/B` (called in one condition, no coverage in the other) and `low_support`. Without
  `--counts-a/--counts-b` a site called in one condition only is `unique_to_A/B` and not tested (no data
  in the other condition).
* **Statistics.** Per site: pooled rates, `delta` (A − B) with the Newcombe hybrid score 95 % interval,
  the Mantel-Haenszel common odds ratio (log2) with the interval of Robins, Breslow and Greenland, the
  CMH test (Fisher's exact test without replicates), the Breslow-Day (Tarone) test of homogeneity of
  the replicates, and `rep_agree` / `rep_pairs`, the replicate pairs that differ in the direction of
  `delta`. `padj` is Benjamini-Hochberg over **all** tests (the meRanCompare FDR file only adjusts
  the sites that already passed `--sig`, which makes it anti-conservative), after independent filtering
  on the coverage (`--no-indep-filter` to switch off). `significant`: `padj` ≤ `--fdr`, |delta| ≥
  `--min-delta` (and `--min-fc` if given).
* **Summary** `compare_<A>_vs_<B>_stats.tsv` (site classes, tested, significant, up / down,
  correlation of the methylation rates between all samples, significant sites by biotype and region
  with `--gtf`) and `_hist.tsv`.
* **Figure** `compare_<A>_vs_<B>.png`: volcano, rates A vs B, difference by coverage, rate
  distributions, site classes, replicate correlation heatmap and, with `--gtf`, the significant sites by
  gene biotype and region.

`--no-extended` writes only the meRanCompare files. The beta-binomial alternative is `merantk joint`:

### 9.1 Replicates: `merantk joint`

`merantk compare` tests the sites that are in the call tables with a Cochran-Mantel-Haenszel test:
the variation between replicates is not modelled and a site that missed a threshold in one sample is
not a count of zero. `merantk joint` works on the counts of **all samples at the union of the called
sites** (section 8.6) and gives, per group, a pooled call and, between groups, a test with a
beta-binomial model:

```bash
# design.tsv (tab or comma separated): the counts file of every sample (paths relative to the table)
#   sample  group  counts
#   WT_1    WT     WT_1.counts.txt
#   ...
merantk joint -d design.tsv -o joint/                      # all pairs of groups
merantk joint -d design.tsv -o joint/ --contrast KO:WT     # A:B, difference = A - B
merantk joint -d design.tsv -o joint/ --gtf genes.gtf      # gene symbols (not ids) in geneName and the plot labels
```

**Consensus per group** (`consensus_<group>.tsv`). The counts of the replicates are pooled
(`C_count`, `cov` = C + converted) and tested against the pooled background (the coverage weighted
mean of the non-conversion rates `CR` of the replicates, `--default-nonconv` where there is none):
`p-value` = P(X ≥ C | cov, background). A site is *tested* with at least `--min-cov` pooled reads,
`--min-c` unconverted Cs and a rate of `--min-meth-rate`; BH over the tested sites gives
`p-value_adj`; it is *called* (`called` = 1) with `p-value_adj` ≤ `--fdr` and at least `--min-rep`
(at most the group size) supporting replicates, which are replicates with at least `--min-cov-rep`
reads and a rate of `--min-meth-rate-rep`. The table lists the counts of every replicate.
Only sites whose reference base on their strand is a C are tested (`refBase` C; counts files without
a `refBase` column are not filtered). The union of the called sites also holds the calls of state MV
(section 8): a C read where the reference has a T (or A/G). Bisulfite conversion cannot make a C out
of a T, so such a site is a variant (where a methylated C cannot be told from the variant itself) or a
sequencing error (for example the Illumina errors after GG, which turn a T into a C). On real HeLa data (Huang et al. 2019) a third of the
consensus calls were such sites (83% with GG directly 5'), none of them supported by UBS-seq and 4%
lower in the NSUN2 knockout (42% of all calls).
`--non-c-ref` tests them again (as before).

**Differential methylation** (`diff_<A>_vs_<B>.tsv`). The sites with at least `--min-cov-group` pooled
reads in both groups are tested. The model has one methylation rate per group and an
over-dispersion ρ per site (Var(C) = n μ (1−μ) (1 + (n−1) ρ)). ρ is estimated per site (method of
moments) and shrunk towards a common prior over all sites (empirical Bayes, the idea of DSS and
limma); the Wald test of the difference of the two rates uses a t distribution with the residual plus
the prior degrees of freedom. The p-values are adjusted by Benjamini-Hochberg after **independent
filtering** on the total coverage (the coverage quantile that gives the most rejections is chosen,
as in DESeq2). Without replicates in the design (no residual degrees of freedom) Fisher's exact test on
the pooled counts is used (`method` = `fisher`). Columns: counts and rate of A and B, `diff` (A − B),
`log2FC`, shrunken `dispersion`, `df`, `p-value`, `p-value_adj`, `method`, `significant` (adjusted
p ≤ `--diff-fdr` and |diff| ≥ `--min-diff`) and the rate of every replicate. `diff_<A>_vs_<B>.png`
shows a volcano and a difference-by-coverage plot.

On simulated data the null p-values are calibrated: 5.6% (3 vs 3 replicates, common dispersion) and
3.7% (three dispersion levels, slightly conservative) of the sites below 0.05, where a binomial test
without over-dispersion gives 29%. With 3 vs 3 replicates and a difference of 40 percentage points,
87% of the planted sites were found at 93% precision (70% / 93% with 2 vs 2 replicates).

Also written: `joint_stats.tsv` (summary), `joint_hist.tsv` (histograms). Covariates (batch) are not
modelled yet.

| option | default | description |
|---|---|---|
| `-d, --design` | required | Design table: `sample`, `group`, `counts`. |
| `-o, --out-dir` | `.` | Output directory. |
| `--contrast` | all pairs | `GROUPA:GROUPB`, comma separated. |
| `--min-cov`, `--min-c`, `--min-meth-rate` | 20, 3, 0.1 | Consensus: pooled coverage, unconverted Cs, rate. |
| `--min-cov-rep`, `--min-meth-rate-rep`, `--min-rep` | 5, 0.05, 2 | A replicate supports a site with this coverage and rate; replicates required. |
| `--fdr` | 0.05 | Consensus FDR. |
| `--non-c-ref` | off | Consensus: also test sites whose reference base is not a C (state MV). |
| `--default-nonconv` | 0.01 | Non-conversion rate where the counts have no `CR`. |
| `--min-cov-group` | 10 | Differential: pooled coverage required in both groups. |
| `--diff-fdr`, `--min-diff` | 0.05, 0.1 | Differential: FDR and minimum difference of the rates. |
| `--no-independent-filtering` | off | Plain BH. |
| `--no-plots` | off | No volcano / difference plots. |

---

## 10. Annotating sites: `merantk annotate` (meRanAnnotate)

Annotates meRanCall/meRanCompare result files (`-t`, 1-based positions) or BED files (`-b`) with
the overlapping features of a GFF3 or GTF (`--gtf`) file.

* **Strand:** for a result/BED strand of `+` or `-`, only features on that strand are reported.
  `.` matches both strands.
* **Feature names:**
  * GTF: `transcript_id`, else `gene_name`.
  * GFF3: `Name`, else `gene`.
  * For exons/introns: the transcript.

| option | legacy | default | description |
|---|---|---|---|
| `-t, --tab` | `-t` | – | meRanCall/meRanCompare result file. |
| `-b, --bed` | `-b` | – | BED file (use either `-t` or `-b`). |
| `-g, --gff` | `-g` | required | GFF3 or GTF annotation (may be gzipped). |
| `--gtf` | `-gtf` | off | The annotation is GTF. |
| `-f, --feature` | `-f` | GFF3: `gene\|mRNA\|transcript\|ncRNA`, GTF: `gene\|transcript` | Features, separated by `\|`. GFF3 supports gene, mRNA, transcript, ncRNA, rRNA, tRNA, exon, intron, CDS; GTF supports gene, transcript, exon, intron, CDS, UTR. |
| `--expand` | `-er` | off | One line per overlapping feature. |
| `--report-dist` | `-rd` | off | Add distances to the feature ends (implies `--expand`). |
| `--relative-dist` | `-reld` | off | Distances in % of the feature length. |
| `-o, --out` | `-o` | stdout | Output file. |
| `--chr-prefix`, `--chr-prefix-gff` | `-cp`, `-cpg` | – | Prefix added to the chromosome names of the input / annotation (e.g. `chr`). |

**Output.** Every input line is followed by one more column:

* By default: `feature:name1,name2;feature2:name;`, or `<features>:no_feature;`.
* With `--expand`: one line per hit, `feature:name`.
* With `--report-dist`: six more columns, strand aware. These are the distances 5' end↔5' end,
  3'↔3', 5'↔3', 3'↔5', centre↔5' and centre↔3' of the site/region to the feature.

```bash
merantk annotate -t calls.txt -g genes.gff3 -f "gene|mRNA" --report-dist -o calls_annot.txt
merantk annotate -b calls.bed -g gencode.gtf --gtf -f exon -o calls_exons.txt
```


### 10.1 Classifying sites: `--classify`

With `--classify` (a result table `-t` and a GTF `--gtf`) the line of every site is followed by
columns instead of the feature list of the plain annotation:

| column | content |
|---|---|
| `gene_id`, `gene_name`, `gene_type` | Gene of the site (same strand; `-` outside of genes) and its biotype (`gene_type` or `gene_biotype` of the GTF). |
| `region` | Where the site is in the transcript of the gene in which it is most specific: `CDS` > `5'UTR` > `3'UTR` > `ncRNA_exon` (exon of a transcript without CDS) > `intron` > `intergenic`. UTRs follow from the CDS of the transcript (strand aware). |
| `metagene` | Position along the mRNA, 0 to 1 in the 5'UTR, 1 to 2 in the CDS, 2 to 3 in the 3'UTR (spliced coordinates; `.` for other regions). |
| `motif` | Motif class of the sequence context (`seqContext` column of the call, `--seq-context`; see below), else `other`. |
| `known_site` | With `--known-sites BED`: 1 if the site is in a known site of the BED (strand aware if it has strands). |
| `snp` | With `--snp-vcf`: 1 if an SNV of the (indexed) VCF/BCF is at the site. A SNV can create or destroy a C. |
| `struct_unpaired`, `struct_flag` | With `--structure W --genome FASTA`: see [10.2](#102-secondary-structure---structure). |

**Motif classes** are regular expressions in a tab separated file (`--motifs`; the default is
`motifs.tsv` of the package): `name<TAB>regex`, applied to the upper case context, in which the site
base is replaced by `@`. The first match is the class. The default class `CUCCA-overlap` marks sites
that are one of the Cs of a CUCCA, the motif of NSUN6 on mRNA (Nature Communications 2025,
doi 10.1038/s41467-025-60873-4); which C of the motif is methylated is not distinguished. Add your
classes (for example for tRNA-like contexts) to the file.

`--summary PREFIX` writes `PREFIX_annot_stats.tsv` (sites by region, **gene biotype** with the number
of sites and of genes, motif class, known sites, SNPs, paired sites), `PREFIX_annot_hist.tsv`
(histograms `region`, `biotype`, `metagene`, `metagene_density`, `motif`, `logo_A/C/G/U`),
`PREFIX_annot_stats.png` (regions, gene biotypes, position along the mRNA as histogram with the
density curve, density of the sites along the mRNA, sequence logo, region by biotype),
`PREFIX_logo.png` and `PREFIX_logo_pfm.tsv`.

* **Density along the mRNA.** Gaussian kernel density (Silverman bandwidth) of the `metagene` values,
  reflected at 0 and 3 so that it does not fall at the ends; it integrates to 1 over [0, 3].
* **Sequence logo.** `--logo-flank N` (default 5) bases around the site, centred at the C, on the
  strand of the RNA, from the `seqContext` column (`--seq-context` in the call) or, if that is
  shorter, from `--genome`. Letter height = frequency × information content (bits) with the
  small-sample correction of Schneider et al. (1986); T is shown as U.
* **Biotypes.** Sites in genes by `gene_type` / `gene_biotype`, with the number of distinct genes
  that carry sites.

```bash
merantk annotate -t calls_FDR_0.01.txt -g gencode.gtf --gtf --classify --structure 100 --genome genome.fa \
   --known-sites known_m5C.bed --snp-vcf dbsnp.vcf.gz --summary calls -o calls_classified.txt -p 8
```

### 10.2 Secondary structure: `--structure`

Bisulfite deaminates only single-stranded C. A C in a stem that persists under the conditions of the
reaction (about 60 °C, high salt) can stay unconverted and look methylated. `--structure W --genome FASTA`
([ViennaRNA](https://www.tbi.univie.ac.at/RNA/), optional dependency) folds ±W bases around every site,
taken from the strand of the RNA, and appends two columns:

| column | content |
|---|---|
| `struct_unpaired` | Probability that the site is unpaired, from the partition function of the window, which is centred on the site. Base pairs span at most `--struct-span` nt, capped at W. `.` if the contig is not in the FASTA. |
| `struct_flag` | 1 if `struct_unpaired` < `--struct-max-unpaired` (default 0.2): the site is in a stable structure. |

The other options are `--struct-temp` (folding temperature, default 60 °C) and `--struct-salt` (mol/l,
default 0, which means the ViennaRNA default). `-p N` folds sites in N processes. The cost is about
50 ms per site with one worker at W = 100.

With `--classify --summary PREFIX` the sequence logo and the motif classes are also made **without the
flagged sites**, so that the motif of the m5C sites can be seen without Cs that may be unconverted: the
files `PREFIX_logo_unflagged.png` and `PREFIX_logo_unflagged_pfm.tsv`, the histograms `motif_unflagged` and
`logo_unflagged_A/C/G/U` in `PREFIX_annot_hist.tsv`, and the number of remaining sites and the information
content in `PREFIX_annot_stats.tsv`. Sites that could not be folded count as not flagged.

The command works on a table alone, without an annotation file:
`merantk annotate -t calls.txt --structure 100 --genome genome.fa -p 8 -o calls_struct.txt`. It also
works together with `--classify`, and then `--summary` counts the flagged sites.

Some things to keep in mind:

* **Use it as a flag, not as a filter.** Real m5C sites sit in structured RNA, for example tRNA C48–C50
  (NSUN2) and C38 (DNMT2). A site with `struct_flag` 1 is a *candidate* for incomplete conversion. It is
  strong evidence only together with the empirical signs in the call: a high `localNC` (`--local-bg`),
  clustered non-conversion (`--c-cluster`) and reads that fail `--read-nonconv-alpha`.
* **The prediction comes from sequence alone.** Proteins, long-range contacts and modifications are not
  modelled. The default of 60 °C reflects the bisulfite reaction. In the Nsun2 knockout test data,
  however, 37 °C separated artefacts from real sites slightly better (see `struct-calibrate`). On random
  sequence with 50 % GC, about a quarter of the positions are flagged at the defaults; the expected rate
  for the sites themselves comes from `--struct-background`.
* **The window is the reference sequence of the table.** A genome table ignores splicing. For sites in
  transcript coordinates (meRanT), pass the transcriptome FASTA as `--genome`.
* **Why a centred window and not RNAplfold.** RNAplfold averages over all windows that contain the site,
  and so counts a site as unpaired in every window that cuts its stem. A tRNA acceptor stem, for
  example, would never be flagged.

**Is the flag rate meaningful? Background and calibration.** The share of flagged sites depends on the
sequence context of the sites (m5C sites are often followed by Gs, which pair easily), on W, the
temperature and the threshold. On its own it does not say how many sites are unconverted Cs.

* **Expected rate, `--struct-background K`.** For every site, K control Cs are folded with the same
  settings. They are on the same strand, within `--struct-bg-window` nt (default 1000), and have the same
  two 3' bases if possible (else the same next base, else any C). They are never a site of the table,
  and the choice is reproducible.
  * `--summary` then reports the expected flag rate and the **enrichment** (flagged share of the sites
    divided by that of the controls, with a 95 % confidence interval), overall and by biotype.
  * The plot overlays the control distribution.
  * An enrichment near 1 means the flag rate is explained by the context.
  * The cost is K+1 folds per site.
* **Calibration with a knockout, `merantk util struct-calibrate`.** See section 11.

---

## 11. Helper tools: `merantk util`

### `merantk util size-factors`

Library size factors with the median-of-ratios method (Anders & Huber 2010). The input is a tab
separated count table, `feature<TAB>count_sample1<TAB>count_sample2...`. Lines starting with `#`
or `_` (e.g. htseq-count summary lines) are ignored, as are features with a zero count in any
sample.

```bash
paste ctrl1.counts ctrl2.counts treat1.counts treat2.counts | cut -f1,2,4,6,8 > all_counts.txt
merantk util size-factors -cf all_counts.txt -cn ctrl1,ctrl2,treat1,treat2
```

### `merantk util refseq2gene`

Creates the transcript to gene map for `merantk t align --id2gene` from a RefSeq RNA FASTA file.
Both old (`>gi|...|ref|NM_x.y| ... (Gene) ...`) and new (`>NM_x.y description (Gene), ...`)
headers are supported. Transcripts without a gene symbol get `Unknown`.

```bash
merantk util refseq2gene -f mouse.rna.fna -m mouse.t2g.map
```

For other transcriptomes (e.g. GENCODE, tRNA collections), write the map yourself:
`transcript_id<TAB>gene<TAB>length`. The transcript IDs must match the FASTA IDs (first word of the
header).

---


### `merantk util struct-calibrate`: is the structure flag useful for these data?

`merantk util struct-calibrate` uses a `merantk joint` table of a methyltransferase knockout against the
wild type (e.g. Nsun2) to check whether `struct_flag` separates real sites from artefacts. It splits the
sites into two classes:

* **dependent**: significantly lower in the knockout, and wild-type rate ≥ `--min-rate`. These are real
  m5C sites.
* **persistent**: methylated in the knockout (≥ `--min-rate`), not significant, and not of an excluded
  motif class (`--exclude-motifs`, default `CUCCA-overlap`, NSUN6). This class is enriched for artefacts,
  but it also holds real sites of other enzymes (e.g. tRNA and rRNA sites).

Both classes (at most `--max-sites` each) are folded at every temperature of `--temps`. The output:

* the **AUC** of paired-ness for persistent against dependent sites (0.5: no separation);
* the flagged share of both classes per threshold;
* the threshold of maximal Youden J, and the largest threshold that flags at most 5 % of the dependent
  sites;
* files `PREFIX_struct_calib.tsv`, `_struct_calib_thresholds.tsv` and `_struct_calib.png` (ROC curves,
  flagged share vs threshold).

```bash
merantk util struct-calibrate -d joint/diff_KO_vs_WT.tsv --ko KO --genome genome.fa \
   --temps 37,60,70 -p 16 -o calib
```

In the Nsun2 KO test data (mouse ESC and NEC, three comparisons), the AUC was 0.55–0.62, best at 37 °C.
Persistent sites are more often paired than NSUN2 sites, but no threshold removes a useful share of them
without flagging a large share of the real sites as well. Use `struct_flag` as a weak, supporting signal.

## 12. Performance and resources

* **meRanCall:**
  * Scales with `-p`. The genome is processed in `--region-size` chunks (default 2 Mb), so even a
    single chromosome is split.
  * Memory per worker grows with the number of reads in a chunk. Lower `--region-size` for very
    deep data.
* **Genome aligners:**
  * Run two aligner processes (C2T and G2A genome) at the same time, each with `t/2` threads.
  * STAR needs about 2× the memory of a normal STAR run on the same genome: roughly 60 GB for
    human/mouse, 2–3 GB for the chr19 test data. HISAT2 needs much less (about 15 GB for human).
  * With `--star-opt genomeLoad=LoadAndKeep`, STAR keeps the genome in shared memory between runs.
    This is incompatible with `--gtf` at align time.
* **Post-processing:** the processing of aligner output can use several processes (`--workers`).
  It is rarely the bottleneck.
* **Disk:**
  * The converted reads are streamed to the aligners through named pipes in `--tmp-dir` (default:
    the output directory); no converted FASTQ file is written. `--tmp-dir` must be on a file
    system that supports named pipes (any local disk or NFS does).
  * STAR writes no temporary `Aligned.out.sam.chunkN` files: its output is reordered in memory.
  * Alignments are streamed directly into `samtools sort`; no SAM file is written. While sorting,
    samtools stores compressed temporary chunks in a `bamsort_*` directory next to the output (or in
    `--tmp-dir`).
* **Rough timings** with 4 threads on the test data:
  * meRanGh align: 4 s (single-end), 8 s (paired-end)
  * meRanCall: 3–4 s

  See [MIGRATION.md](MIGRATION.md#speed-test-results) for the comparison with meRanTK 1.3.

---

## 13. Troubleshooting

| message / problem | cause and solution |
|---|---|
| `... executable 'STAR' not found` | The aligner is not on `PATH`. Activate the conda environment or pass `--star/--hisat2/--bowtie2`. |
| `the provided fasta file and SAM/BAM seem not to match` | `merantk call` needs the **unconverted** reference that was used for the alignment, with identical sequence names and lengths. |
| `could not index ... (is it coordinate sorted?)` | Sort the BAM file (`samtools sort`) or pass the `_sorted.bam` written by the aligners. |
| `Could not determine quality score offset` | Pass `--qs-offset 33` (or 64). |
| `... are not properly paired` | Mate 1 and mate 2 files must have the reads in the same order with the same names. Re-pair them (e.g. with `pairfq` or `repair.sh` from BBTools). |
| Few reads aligned with STAR | The defaults require 90% of the read to align. Lower `--star-opt outFilterScoreMinOverLread=0.4` and `outFilterMatchNminOverLread=0.4`, and check that `--sjdb-overhang` fits the read length. |
| `the supplied BS index ... does not exist or is corrupted` | Build the index with `merantk gs mkbsidx` and use the directory that contains `C2T/` and `G2A/`. |
| No calls | Check the m-bias plot and the summary (conversion rate). Lower `--min-cov`/`--min-c` for low coverage data. Check `--c-cutoff` for long reads: reads with more Cs are discarded as unconverted. |
| Results differ between thread counts with HISAT2 | Expected, see 6.1. Use the same `-t`. |
| Results differ from meRanTK 1.x | See [MIGRATION.md](MIGRATION.md). Most differences are bug fixes. `--legacy-binom` restores the old binomial test. |

Run any command with `--debug` to get full error tracebacks.

---

### References

* Lister R. et al. (2009) Human DNA methylomes at base resolution show widespread epigenomic
  differences. *Nature* 462:315–322 (binomial methylation test).
* Barturen G. et al. (2013) MethylExtract: high-quality methylation maps and SNV calling from
  whole genome bisulfite sequencing data. *F1000Research* 2:217 (methylation rate p-value).
* Anders S., Huber W. (2010) Differential expression analysis for sequence count data.
  *Genome Biology* 11:R106 (size factors).
* Rieder D., Amort T., Kugler E., Lusser A., Trajanoski Z. (2016) meRanTK: methylated RNA analysis
  ToolKit. *Bioinformatics* 32(5):782–785.
