# Changelog

## 2.0.0 (unreleased)

First release of meRanTK 2, a from-scratch Python rewrite of
[meRanTK 1.x](https://github.com/icbi-lab/meRanTK) (Perl). The command line of every tool
(`meRanT`, `meRanGs`, `meRanGh`, `meRanCall`, `meRanCompare`, `meRanAnnotate`) stays compatible;
see [docs/MIGRATION.md](docs/MIGRATION.md) for the option mapping and for behaviour that changed
on purpose.

Highlights over 1.3.1:

- **Calling filters** (`merantk call`): reference-aware C counting (`--c-count ref`), a per-read
  binomial non-conversion test (`--read-nonconv-alpha`), a cluster filter (`--c-cluster`), and a
  local non-conversion background (`--local-bg`), aimed at the main false-positive source of
  RNA-BSseq (structured RNA resisting conversion). All off by default.
- **`merantk joint`**: replicate-aware differential methylation with a beta-binomial model and
  shrunken dispersion, consensus calls per group, independent filtering on coverage, and a Fisher
  fallback without replicates.
- **`merantk compare`**: counts-based site classes (`shared`/`gained_in_*`/`uncovered_in_*`), a
  Newcombe confidence interval on the rate difference, a Mantel-Haenszel common odds ratio with a
  Breslow-Day heterogeneity test, BH over all tested sites with independent filtering (no p-value
  prefilter), replicate agreement, and volcano/scatter/biotype plots with gene labels.
- **`merantk annotate --classify`**: gene biotype statistics and plots, a metagene density curve
  along the mRNA, and a sequence logo of the m5C site context.
- **`merantk annotate --structure`**: the unpaired probability of every site, folded at the bisulfite
  temperature (ViennaRNA, ±W window centred on the site), and a `struct_flag` for sites in a stable
  stem, which are candidates for incomplete conversion. It works on a call table without a GTF and
  runs in parallel (`-p`).
  With `--classify --summary` the sequence logo and the motif classes are also made without the flagged
  sites (`_logo_unflagged.png`).
  `--struct-background K` folds K matched control Cs per site and reports the expected flag rate and the
  enrichment of flagged sites over it. **`merantk util struct-calibrate`** measures how well the flag
  separates real sites from artefacts with a knockout (AUC, flagged share per threshold, recommended
  threshold).
- **Robustness**: a worker-pool replacement that detects a killed (e.g. out-of-memory) aligner or
  calling worker instead of hanging.
- **`--gene-conv-rate` without a GTF**: meRanT (transcriptome/bowtie2) alignments carry their gene
  as the `ZG` BAM tag, so `merantk call`/`merantk call --counts-only` can now estimate a per-gene
  conversion-rate background from it directly, without a genome-coordinate GTF lookup. Previously
  `--gene-conv-rate` required `--gtf` and so always fell back to the flat global background for
  meRanT, which was far more conservative than the per-gene background the genome aligners got.
- **Gene symbols for transcript-coordinate sites**: `merantk compare`/`merantk joint --gtf` now
  resolve the gene symbol, biotype and region (5'UTR/CDS/3'UTR/ncRNA_exon, or `antisense`) of a
  site given as a transcript position (meRanT), the same as for genome-coordinate sites; previously
  these sites had no gene annotation at all (`compare`) or only the Ensembl gene id (`joint`).

Not carried over from 1.x: the `extutil/` bundled aligner binaries (use the ones on `PATH`, see
`environment.yml`); `merantk.yml`.
