#!/usr/bin/env bash
# 5. tidk explore: de novo discovery of repeat motifs over-represented near contig ends
#    (k = 5-12, terminal 2% of each contig, repeat-run threshold 100), with no assumed motif.
#    Then tidk search for the coccidian TTTAGGG motif to plot its distribution.
# Usage: 05_tidk_explore.sh <assembly.fa[.gz]> <label> <outdir>
set -euo pipefail
ASM=$1; LAB=$2; OUT=$3
mkdir -p "$OUT"
FA=$OUT/$LAB.tmp.fa; zcat -f "$ASM" > "$FA"
V=$(tidk --version | awk '{print $2}')
if [[ $(printf '%s\n' 0.2.4 "$V" | sort -V | head -1) == 0.2.4 ]]; then
  # tidk >= 0.2.4: --distance is a proportion of contig length
  tidk explore -m 5 -x 12 -t 100 --distance 0.02 "$FA" > "$OUT/$LAB.tidk_explore.tsv" 2> "$OUT/$LAB.tidk_explore.log"
  tidk search -s TTTAGGG -o "$LAB.TTTAGGG" -d "$OUT" -w 10000 "$FA" 2>> "$OUT/$LAB.tidk_explore.log"
else
  tidk explore -f "$FA" -o "$LAB" -d "$OUT" -m 5 -x 12 -t 100 > "$OUT/$LAB.tidk_explore.tsv"
fi
rm -f "$FA"
