#!/usr/bin/env bash
# 7. Telomere screens of unassembled reads.
#    a) directed motif scan (TTTAGGG/CCCTAAA, TTTAGG/CCTAAA, TTAGGG/CCCTAA, + controls):
#       >= 3 tandem copies; terminal window 500 bp for long reads, 20 bp for Illumina reads
#    b) TeloSearchLR / TideHunter de novo terminal-repeat ranking for long reads
#       (-k 4 -K 20 -t 1000 -m 1 -M 100 -n 6000), on a subsample of reads >= 2 kb
# Usage: 07_read_screens.sh <reads.fastq|fasta> <label> <outdir> <longread|illumina> [threads]
# Needs: TeloSearchLR.py in $TELOSEARCHLR (path to script) and TideHunter on PATH.
set -euo pipefail
READS=$1; LAB=$2; OUT=$3; TYPE=$4; T=${5:-16}
HERE=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$OUT"
EDGE=500; [[ $TYPE == illumina ]] && EDGE=20
python3 "$HERE/core/telo_read_scan.py" "$READS" "$OUT/$LAB" --label "$LAB" --edge $EDGE --threads "$T" 2> "$OUT/$LAB.scan.log"

if [[ $TYPE == longread && -n ${TELOSEARCHLR:-} ]]; then
  mkdir -p "$OUT/telosearch_$LAB"
  # subsample to ~5 Gb of reads >= 2 kb so runs are comparable between datasets
  BASES=$(awk -F'\t' '$2=="ANY"{print $5}' "$OUT/$LAB.summary.tsv")
  P=$(python3 -c "print(min(1.0, 5e9/max(1,$BASES)))")
  seqkit seq -m 2000 "$READS" | seqkit sample -p "$P" -s 11 | seqkit fq2fa > "$OUT/telosearch_$LAB/$LAB.fa" 2>/dev/null || \
  seqkit seq -m 2000 "$READS" | seqkit sample -p "$P" -s 11 > "$OUT/telosearch_$LAB/$LAB.fa"
  ( cd "$OUT/telosearch_$LAB" && python3 "$TELOSEARCHLR" -f "$LAB.fa" -k 4 -K 20 -t 1000 -m 1 -M 100 -n 6000 -c "$T" ) \
      > "$OUT/telosearch_$LAB.log" 2>&1
  rm -f "$OUT/telosearch_$LAB/$LAB.fa"
fi
