#!/usr/bin/env bash
# Produce reference ("golden") outputs with the original Perl meRanTK (the meRanTK 1.x repo,
# https://github.com/icbi-lab/meRanTK) on its testdata/.
# Requires the conda env "merantk" (perl + Bio::DB::Sam + aligners), see that repo's merantk.yml.
#
#   scripts/make_golden.sh [OUTDIR]   (default: golden/perl)
#
# MERANTK1_ROOT: checkout of the Perl meRanTK repo (default: ../meRanTK next to this repo).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PERL_ROOT="${MERANTK1_ROOT:-$ROOT/../meRanTK}"
OUT="${1:-$ROOT/golden/perl}"
IDX="$ROOT/golden/idx-perl"
ENV_BIN="${MERANTK_PERL_ENV:-$HOME/.conda/envs/merantk}/bin"
export PATH="$ENV_BIN:$PATH"
T=${THREADS:-2}
TD="$PERL_ROOT/testdata"
SRC="$PERL_ROOT/src"
mkdir -p "$OUT" "$IDX"
cd "$OUT"

# The Perl tools look for bundled aligners in $instDir/extutil; run copies from
# a directory without extutil so that the conda aligners on PATH are used.
BIN="$OUT/bin"; mkdir -p "$BIN"
for t in meRanT meRanGs meRanGh meRanCall meRanCompare meRanAnnotate; do
    cp "$SRC/$t.pl" "$BIN/$t.pl"
done

run() { echo "=== $*" >&2; local name=$1; shift; /usr/bin/time -v "$@" > "$OUT/$name.stdout" 2> "$OUT/$name.log"; }

step() { [[ -z "${ONLY:-}" || " $ONLY " == *" $1 "* ]]; }

if step meRanT; then
run meRanT_idx perl "$BIN/meRanT.pl" mkbsidx -t $T -fa "$TD/refSeq/mm10.refSeqRNA-noPRED.500.fa" -id "$IDX/meRanTIDX"
run meRanT_se perl "$BIN/meRanT.pl" align -t $T -f "$TD/fastq/clean_KHOD_400k_test.fastq" \
    -i2g "$TD/refSeq/mm10.refSeqRNA-noPRED.500.t2g.map" -o "$OUT/res" -S meRanT_test.sam \
    -x "$IDX/meRanTIDX/mm10.refSeqRNA-noPRED.500_C2T" -MM -ra -un
run meRanT_se_a perl "$BIN/meRanT.pl" align -t $T -a -f "$TD/fastq/clean_KHOD_400k_test.fastq" \
    -i2g "$TD/refSeq/mm10.refSeqRNA-noPRED.500.t2g.map" -o "$OUT/res" -S meRanT_test_a.sam \
    -x "$IDX/meRanTIDX/mm10.refSeqRNA-noPRED.500_C2T"
run meRanT_pe perl "$BIN/meRanT.pl" align -t $T -f "$TD/fastq/r1.fastq" -r "$TD/fastq/r2.fastq" \
    -i2g "$TD/refSeq/mm10.refSeqRNA-noPRED.500.t2g.map" -o "$OUT/res" -S meRanT_test_pe.sam \
    -x "$IDX/meRanTIDX/mm10.refSeqRNA-noPRED.500_C2T" -fmo -mbp
run meRanT_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanT_test.sam" \
    -f "$TD/refSeq/mm10.refSeqRNA-noPRED.500.fa" -tref -o "$OUT/res/meRanT_meRanCall_m5Ct.txt" \
    -md 5 -cr 0.99 -mBQ 30 -sc 5 -fdr 0.05
run tRNA_idx perl "$BIN/meRanT.pl" mkbsidx -t $T -fa "$TD/tRNAs/mm10.tRNAs.20140204.fa" -id "$IDX/meRanT_tRNA_IDX"
run tRNA_se perl "$BIN/meRanT.pl" align -t $T -f "$TD/fastq/clean_KHOD_400k_test.fastq" \
    -i2g "$TD/tRNAs/mm10.tRNA.20140204.map" -o "$OUT/res" -S meRanT_tRNA_test.sam \
    -x "$IDX/meRanT_tRNA_IDX/mm10.tRNAs.20140204_C2T"
run tRNA_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanT_tRNA_test.sam" \
    -f "$TD/tRNAs/mm10.tRNAs.20140204.fa" -tref -o "$OUT/res/meRanT_tRNA_meRanCall_m5Ct.txt" \
    -md 5 -cr 0.99 -mBQ 30 -sc 5
fi

if step meRanGh; then
run meRanGh_idx perl "$BIN/meRanGh.pl" mkbsidx -t $T -fa "$TD/mm10/chr19.fa" -id "$IDX/meRanGhIDX"
run meRanGh_se perl "$BIN/meRanGh.pl" align -t $T -f "$TD/fastq/clean_KHOD_400k_test.fastq" \
    -id "$IDX/meRanGhIDX" -bg -o "$OUT/res" -S meRanGh_test.sam -MM -un
run meRanGh_se_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanGh_test_sorted.bam" \
    -f "$TD/mm10/chr19.fa" -gref -o "$OUT/res/meRanGh_meRanCall_m5Cs.txt" -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
run meRanGh_pe perl "$BIN/meRanGh.pl" align -t $T -f "$TD/fastq/r1.fastq" -r "$TD/fastq/r2.fastq" \
    -id "$IDX/meRanGhIDX" -bg -o "$OUT/res" -S meRanGh_test_pe.sam -mbp -dt -MM -un
run meRanGh_pe_fmo perl "$BIN/meRanGh.pl" align -t $T -f "$TD/fastq/r1.fastq" -r "$TD/fastq/r2.fastq" \
    -id "$IDX/meRanGhIDX" -o "$OUT/res" -S meRanGh_test_pe_fmo.sam -fmo -MM
run meRanGh_pe_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanGh_test_pe_sorted.bam" \
    -f "$TD/mm10/chr19.fa" -gref -o "$OUT/res/meRanGh_pe_meRanCall_m5Cs.txt" \
    -gtf "$TD/mm10/gencode_mm10_chr19.gtf" -C_cutoff 5 -mcov 5 -mc 1 -mr 0.1 -ei 0.1 -fdr 0.05 \
    -np -gcr -rl 150 -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
fi

if step meRanGs; then
run meRanGs_idx perl "$BIN/meRanGs.pl" mkbsidx -t $T -fa "$TD/mm10/chr19.fa" \
    -GTF "$TD/mm10/ref_GRCm38.p2_top_level_no_prediction_chr19_sort.gff3" -GTFtagEPT Parent -GTFtagEPG gene \
    -id "$IDX/meRanGsIDX"
run meRanGs_se perl "$BIN/meRanGs.pl" align -t $T -f "$TD/fastq/clean_KHOD_400k_test.fastq" \
    -id "$IDX/meRanGsIDX" -bg -o "$OUT/res" -S meRanGs_test.sam -MM -un --star_genomeLoad NoSharedMemory
run meRanGs_se_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanGs_test_sorted.bam" \
    -f "$TD/mm10/chr19.fa" -gref -o "$OUT/res/meRanGs_meRanCall_m5Cs.txt" -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
run meRanGs_pe perl "$BIN/meRanGs.pl" align -t $T -f "$TD/fastq/r1.fastq" -r "$TD/fastq/r2.fastq" \
    -id "$IDX/meRanGsIDX" -bg -o "$OUT/res" -S meRanGs_test_pe.sam -mbp -dt -MM -un \
    -star_outFilterScoreMinOverLread 0.40 --star_genomeLoad NoSharedMemory
run meRanGs_pe_call perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/meRanGs_test_pe_sorted.bam" \
    -f "$TD/mm10/chr19.fa" -gref -o "$OUT/res/meRanGs_pe_meRanCall_m5Cs.txt" \
    -gtf "$TD/mm10/gencode_mm10_chr19.gtf" -C_cutoff 5 -mcov 5 -mc 1 -mr 0.1 -ei 0.1 -fdr 0.05 \
    -np -gcr -rl 150 -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
fi

if step lax; then
# lax settings -> many calls, exercises most code paths of meRanCall
for b in meRanGh_test_sorted meRanGh_test_pe_sorted meRanGs_test_sorted meRanGs_test_pe_sorted; do
  [[ -r "$OUT/res/$b.bam" ]] || continue
  run lax_$b perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/$b.bam" -f "$TD/mm10/chr19.fa" -gref \
      -o "$OUT/res/lax_$b.txt" -mcov 3 -mc 1 -mr 0.05 -snr 0.5 -Cco 10 -cr 0.99 -ei 0.1 -fdr 0.1 -bed63 -np -sc 3 -rUP
  run laxgcr_$b perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/$b.bam" -f "$TD/mm10/chr19.fa" -gref \
      -o "$OUT/res/laxgcr_$b.txt" -mcov 3 -mc 1 -mr 0.05 -snr 0.5 -Cco 10 -gcr -gtf "$TD/mm10/gencode_mm10_chr19.gtf" -fdr 0.1 -fdrRate -fet
  run laxnocr_$b perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/$b.bam" -f "$TD/mm10/chr19.fa" -gref \
      -o "$OUT/res/laxnocr_$b.txt" -mcov 3 -mc 1 -mr 0.05 -snr 0.5 -Cco 10 -md 3 -fs5 2 -fs3 3 -rs5 1 -rs3 2 -rl 100 -fdr 0.1
  run laxaza_$b perl "$BIN/meRanCall.pl" -p $T -s "$OUT/res/$b.bam" -f "$TD/mm10/chr19.fa" -gref \
      -o "$OUT/res/laxaza_$b.txt" -mcov 3 -mc 1 -mr 0.05 -snr 0.5 -Cco 10 -aza -cr 0.99
done
fi

if step post; then
# meRanCompare / meRanAnnotate were never exercised by the old tests.
R="$OUT/res"
mkdir -p "$OUT/cmp_rep" "$OUT/cmp_fet" "$OUT/cmp_sf"
(cd "$OUT/cmp_rep" && run compare_rep perl "$BIN/meRanCompare.pl" -fa "$R/lax_meRanGh_test_sorted.txt,$R/lax_meRanGh_test_pe_sorted.txt" \
    -fb "$R/lax_meRanGs_test_sorted.txt,$R/lax_meRanGs_test_pe_sorted.txt" -na Gh -nb Gs -sig 0.5 -fdr 0.5)
(cd "$OUT/cmp_fet" && run compare_fet perl "$BIN/meRanCompare.pl" -fa "$R/lax_meRanGh_test_pe_sorted.txt" \
    -fb "$R/lax_meRanGs_test_pe_sorted.txt" -na Gh -nb Gs -sig 0.5 -fdr 0.5)
(cd "$OUT/cmp_sf" && run compare_sf perl "$BIN/meRanCompare.pl" -fa "$R/lax_meRanGh_test_sorted.txt,$R/lax_meRanGh_test_pe_sorted.txt" \
    -fb "$R/lax_meRanGs_test_sorted.txt,$R/lax_meRanGs_test_pe_sorted.txt" -na Gh -nb Gs -sfa 1.2,0.8 -sfb 1.1,0.9 -sig 0.5 -mr 1)
run annotate_gff perl "$BIN/meRanAnnotate.pl" -t "$R/lax_meRanGh_test_pe_sorted.txt" \
    -g "$TD/mm10/ref_GRCm38.p2_top_level_no_prediction_chr19_sort.gff3" -o "$R/annot_gff.txt"
run annotate_gff_rd perl "$BIN/meRanAnnotate.pl" -t "$R/lax_meRanGh_test_pe_sorted.txt" \
    -g "$TD/mm10/ref_GRCm38.p2_top_level_no_prediction_chr19_sort.gff3" -rd -o "$R/annot_gff_rd.txt"
run annotate_gtf perl "$BIN/meRanAnnotate.pl" -t "$R/lax_meRanGh_test_pe_sorted.txt" \
    -g "$TD/mm10/gencode_mm10_chr19.gtf" -gtf -er -o "$R/annot_gtf.txt"
run annotate_bed perl "$BIN/meRanAnnotate.pl" -b "$R/lax_meRanGh_test_pe_sorted.bed" \
    -g "$TD/mm10/ucsc_mm10_chr19.gtf" -gtf -f "exon" -o "$R/annot_bed.txt"
fi
echo "golden outputs in $OUT" >&2
