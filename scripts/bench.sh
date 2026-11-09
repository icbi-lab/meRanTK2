#!/usr/bin/env bash
# Wall time / peak memory of the Python tools vs. the Perl tools (from the golden logs made by
# make_golden.sh) on the meRanTK 1.x testdata/.
#   scripts/bench.sh [THREADS]
#
# MERANTK1_ROOT: checkout of the Perl meRanTK repo (default: ../meRanTK next to this repo).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PERL_ROOT="${MERANTK1_ROOT:-$ROOT/../meRanTK}"
T=${1:-4}
G="$ROOT/golden/perl"
O="$ROOT/golden/bench"; mkdir -p "$O"
TD="$PERL_ROOT/testdata"
t() { local name=$1; shift; /usr/bin/time -f "%e %M" -o "$O/$name.time" "$@" > "$O/$name.log" 2>&1;
      read -r s m < "$O/$name.time"; ps=$(grep -oP 'Elapsed.*: \K\S+' "$G/$name.log" 2>/dev/null || echo "-");
      printf "%-28s python %7.1fs %7.0fMB   perl %s\n" "$name" "$s" "$((m/1024))" "$ps"; }
t meRanGh_se_call meRanCall -p "$T" -s "$G/res/meRanGh_test_sorted.bam" -f "$TD/mm10/chr19.fa" -gref \
  -o "$O/c1.txt" -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
t meRanGh_pe_call meRanCall -p "$T" -s "$G/res/meRanGh_test_pe_sorted.bam" -f "$TD/mm10/chr19.fa" -gref \
  -o "$O/c2.txt" -gtf "$TD/mm10/gencode_mm10_chr19.gtf" -C_cutoff 5 -mcov 5 -mc 1 -mr 0.1 -ei 0.1 -fdr 0.05 \
  -np -gcr -rl 150 -md 5 -cr 0.99 -mBQ 30 -bed63 -sc 5
t meRanGh_se meRanGh align -t "$T" -f "$TD/fastq/clean_KHOD_400k_test.fastq" -id "$ROOT/golden/idx-py/meRanGhIDX" \
  -bg -o "$O" -S gh_se.sam -MM -un
t meRanGh_pe meRanGh align -t "$T" -f "$TD/fastq/r1.fastq" -r "$TD/fastq/r2.fastq" \
  -id "$ROOT/golden/idx-py/meRanGhIDX" -bg -o "$O" -S gh_pe.sam -mbp -dt -MM -un
