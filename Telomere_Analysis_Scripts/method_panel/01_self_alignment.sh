#!/usr/bin/env bash
# 1. All-versus-all self-alignment of an assembly (minimap2 -x ava-ont).
#    Detects shared subtelomeric / interchromosomal repeat blocks and asks whether
#    self-similarity is concentrated at contig termini.
# Usage: 01_self_alignment.sh <assembly.fa[.gz]> <label> <outdir> [threads]
set -euo pipefail
ASM=$1; LAB=$2; OUT=$3; T=${4:-16}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
minimap2 -x ava-ont -t "$T" "$ASM" "$ASM" 2> "$OUT/$LAB.ava.log" > "$OUT/$LAB.ava.paf"
# summarise: inter/intra-contig alignment bp falling in the terminal 20 kb vs elsewhere
python3 "$HERE/helpers/summarise_self_alignment.py" "$OUT/$LAB.ava.paf" "$LAB" 20000 > "$OUT/$LAB.ava_summary.tsv"
