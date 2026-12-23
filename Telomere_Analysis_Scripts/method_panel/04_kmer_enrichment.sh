#!/usr/bin/env bash
# 4. K-mer enrichment at contig ends (k = 21 and 31).
#    Canonical k-mers counted genome-wide with jellyfish (cross-checked with KMC) and in the
#    terminal 5 kb windows; fold enrichment = terminal frequency / genome-wide frequency.
#    Sensitive to any end-concentrated sequence, telomeric or not.
# Usage: 04_kmer_enrichment.sh <assembly.fa[.gz]> <label> <outdir> [threads]
set -euo pipefail
ASM=$1; LAB=$2; OUT=$3; T=${4:-16}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/tmp_$LAB"
G=$OUT/tmp_$LAB/genome.fa
zcat -f "$ASM" > "$G"
python3 "$HERE/helpers/terminal_windows.py" "$G" 5000 "$OUT/tmp_$LAB/ends.fa"
for K in 21 31; do
  # genome-wide counts: jellyfish
  jellyfish count -C -m $K -s 200M -t "$T" -o "$OUT/tmp_$LAB/g$K.jf" "$G"
  # terminal-window counts
  jellyfish count -C -m $K -s 10M -t "$T" -o "$OUT/tmp_$LAB/e$K.jf" "$OUT/tmp_$LAB/ends.fa"
  jellyfish dump -c -L 3 "$OUT/tmp_$LAB/e$K.jf" > "$OUT/tmp_$LAB/e$K.txt"   # k-mers seen >= 3x at ends
  awk '{print ">"NR"\n"$1}' "$OUT/tmp_$LAB/e$K.txt" > "$OUT/tmp_$LAB/e$K.list.fa"   # query -s wants FASTA
  jellyfish query -s "$OUT/tmp_$LAB/e$K.list.fa" "$OUT/tmp_$LAB/g$K.jf" > "$OUT/tmp_$LAB/g$K.q"
  # KMC cross-check of the genome-wide counts
  kmc -k$K -ci1 -cs1000000 -fm -t"$T" "$G" "$OUT/tmp_$LAB/kmc$K" "$OUT/tmp_$LAB" > /dev/null
  kmc_tools -t"$T" transform "$OUT/tmp_$LAB/kmc$K" dump -s "$OUT/tmp_$LAB/kmc$K.txt" > /dev/null
  python3 "$HERE/helpers/kmer_enrichment.py" "$OUT/tmp_$LAB/e$K.txt" "$OUT/tmp_$LAB/g$K.q" "$OUT/tmp_$LAB/kmc$K.txt" \
      "$OUT/tmp_$LAB/ends.fa" "$G" "$LAB" $K > "$OUT/$LAB.kmer$K.enrichment.tsv"
done
rm -rf "$OUT/tmp_$LAB"
