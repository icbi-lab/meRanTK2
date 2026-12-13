# meRanTK 2

meRanTK, the *methylated RNA analysis Tool Kit*, aligns RNA bisulfite sequencing (RNA-BSseq) and
Aza-IP reads and calls 5-methylcytosine (m5C) sites. This repository is **meRanTK 2**, a from-scratch
Python rewrite of [meRanTK 1.x](https://github.com/icbi-lab/meRanTK) (Perl), with new statistics,
plots and calling filters; see [docs/MIGRATION.md](https://github.com/icbi-lab/meRanTK2/blob/main/docs/MIGRATION.md) for what changed and why.

| command | purpose |
|---|---|
| `merantk t` (`meRanT`)   | align to a transcriptome (Bowtie2) |
| `merantk gh` (`meRanGh`) | align to a genome (HISAT2) |
| `merantk gs` (`meRanGs`) | align to a genome (STAR) |
| `merantk call` (`meRanCall`) | call m5C / Aza-IP sites |
| `merantk compare` (`meRanCompare`) | compare two conditions (CMH / Fisher, Mantel-Haenszel OR, plots) |
| `merantk joint` | replicate-aware beta-binomial differential methylation |
| `merantk annotate` (`meRanAnnotate`) | annotate sites with GFF3/GTF features, biotype stats, sequence logo |
| `merantk util size-factors` / `refseq2gene` | helper tools |

The original Perl command lines still work unchanged, e.g.
`meRanCall -s x.bam -f g.fa -gref -o m5C.txt -mBQ 30 -sc 5`.

## Install

### From PyPI

```bash
pip install merantk                      # Python >= 3.10; pulls pysam, numpy, numba, scipy
pip install 'merantk[plot,fast]'         # + matplotlib (m-bias plots) and isal (faster gzip)
merantk --version
```

While 2.0 is in pre-release, pip only picks it with `--pre` or the exact version
(`pip install merantk==2.0.0rc2`).

pip installs the Python package only. The external tools are not pip packages and must be on `PATH`:
the aligners (STAR, HISAT2, Bowtie2, whichever you use) and samtools; ViennaRNA (Python module `RNA`)
is needed only for `merantk annotate --structure`. For example, with conda:

```bash
conda create -n merantk -c conda-forge -c bioconda python=3.12 samtools star hisat2 bowtie2 viennarna
conda activate merantk
pip install merantk
```

### From source

```bash
git clone https://github.com/icbi-lab/meRanTK2 && cd meRanTK2
conda env create -f environment.yml      # Python, pysam, numpy, numba, scipy, matplotlib, aligners
conda activate merantk-py
pip install .
merantk --version
```

`merantk.def` builds an Apptainer/Singularity image (`apptainer build merantk.sif merantk.def`).

## Quick start

```bash
# genome index (HISAT2) and paired-end alignment
merantk gh mkbsidx --fasta genome.fa --index-dir idx -t 8
merantk gh align -f R1.fq.gz -r R2.fq.gz --index-dir idx -o out -S sample -t 8 \
    --mbias-plot --bedgraph --save-multimappers

# m5C calling
merantk call -s out/sample_sorted.bam -f genome.fa --gref -o out/m5C.txt -p 8 \
    --conversion-rate 0.99 --min-cov 10 --fdr 0.05 --bed63 --seq-context 5
```

See [docs/USAGE.md](https://github.com/icbi-lab/meRanTK2/blob/main/docs/USAGE.md) for the full guide (all commands, options, output formats,
the calling filters, `merantk compare`/`merantk joint`, and `merantk annotate`'s biotype, density
and sequence-logo output).

The [icbi/rnabsseq](https://github.com/icbi-lab/nf-rnabsseq) Nextflow pipeline runs meRanTK 2
end to end (QC, trimming, alignment, calling, annotation, group comparison, MultiQC).

## Development

```bash
pip install -e '.[dev]'
ruff check src tests
pytest -q                 # unit tests (synthetic data)
pytest -m golden          # regression vs. the Perl implementation; needs scripts/make_golden.sh
```

## Citation

Rieder D, Amort T, Kugler E, Lusser A, Trajanoski Z. meRanTK: methylated RNA analysis ToolKit.
*Bioinformatics*. 2016;32(5):782-785. [doi:10.1093/bioinformatics/btv647](https://doi.org/10.1093/bioinformatics/btv647)

## License

GPL-3.0-or-later, see [LICENSE](https://github.com/icbi-lab/meRanTK2/blob/main/LICENSE).
