#!/usr/bin/env bash
# 6. quarTeT cross-checks.
#    TeloExplorer (-c other): picks the most terminally enriched motif from the assembly itself,
#    then tests every contig for a two-sided telomere signal built from that motif.
#    CentroMiner: tandem-repeat centromere candidates (period 2-500 bp, min candidate 1 kb).
# Usage: 06_quartet.sh <assembly.fa[.gz]> <label> <outdir> [threads]
set -euo pipefail
ASM=$1; LAB=$2; OUT=$(realpath -m "$3"); T=${4:-16}
Q=${QUARTET:-quartet}   # quarTeT >= 1.2 (python >= 3.12); set QUARTET=/path/to/env/bin/quartet
mkdir -p "$OUT/$LAB"
cd "$OUT/$LAB"
zcat -f "$ASM" > asm.fa
$Q TeloExplorer -i asm.fa -c other -m 100 -p "$LAB" > teloexplorer.log 2>&1 || echo "TeloExplorer failed" >> teloexplorer.log
$Q CentroMiner -i asm.fa -n 2 -m 500 -l 1000 -t "$T" -p "$LAB" > centrominer.log 2>&1 || echo "CentroMiner failed" >> centrominer.log
rm -f asm.fa
