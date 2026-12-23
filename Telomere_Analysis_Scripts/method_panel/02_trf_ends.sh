#!/usr/bin/env bash
# 2. Tandem Repeats Finder on the terminal 5 kb of every contig end
#    (match 2, mismatch 7, delta 7, PM 80, PI 10, minscore 50, maxperiod 12).
#    Coordinates are mapped back to full contigs; arrays within the terminal 500 bp are flagged.
# Usage: 02_trf_ends.sh <assembly.fa[.gz]> <label> <outdir>
set -euo pipefail
ASM=$1; LAB=$2; OUT=$3
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
python3 "$HERE/helpers/terminal_windows.py" "$ASM" 5000 "$OUT/$LAB.end5kb.fa"
trf "$OUT/$LAB.end5kb.fa" 2 7 7 80 10 50 12 -h -ngs > "$OUT/$LAB.trf.ngs" || true   # trf's exit code is not an error code
python3 "$HERE/helpers/parse_trf_ends.py" "$OUT/$LAB.end5kb.fa" "$OUT/$LAB.trf.ngs" "$LAB" > "$OUT/$LAB.trf_ends.tsv"
rm -f "$OUT/$LAB.end5kb.fa"
