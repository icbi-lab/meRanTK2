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
- **Robustness**: a worker-pool replacement that detects a killed (e.g. out-of-memory) aligner or
  calling worker instead of hanging.

Not carried over from 1.x: the `extutil/` bundled aligner binaries (use the ones on `PATH`, see
`environment.yml`); `merantk.yml`.
