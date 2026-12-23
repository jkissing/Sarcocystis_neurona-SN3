#!/usr/bin/env bash
# 9. Repeat search by self-alignment with nucmer (MUMmer 4) and dot plots.
#    Sequences >= 100 kb only. Two minimum-match settings (-l 72 and -l 100, the "window sizes"
#    of the dot plots); --maxmatch keeps repeated matches so repeat blocks are visible.
#    Off-diagonal hits are summarised by position (terminal 20 kb vs internal).
# Usage: 09_nucmer_selfplot.sh <assembly.fa[.gz]> <label> <outdir> [threads]
set -euo pipefail
ASM=$1; LAB=$2; OUT=$3; T=${4:-16}
mkdir -p "$OUT"
FA=$OUT/$LAB.ge100kb.fa
seqkit seq -m 100000 "$ASM" | sed 's/^>ENA|[^|]*|\([^ ]*\).*/>\1/' > "$FA"
for L in 72 100; do
  P=$OUT/$LAB.self.l$L
  nucmer --maxmatch -l $L -c 100 -t "$T" -p "$P" "$FA" "$FA"
  delta-filter -i 90 -l 500 "$P.delta" > "$P.filt.delta"
  show-coords -rclTH "$P.filt.delta" > "$P.coords"
  mummerplot --png --large --layout -p "$P" "$P.filt.delta" > /dev/null 2>&1 || true
  rm -f "$P.fplot" "$P.rplot" "$P.gp"
done
rm -f "$FA"
