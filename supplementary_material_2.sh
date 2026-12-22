#!/usr/bin/bash
# supplementary_material_2.sh -- intergenic distances between neighboring genes: count, mean, SD and median.
#
# Author: Jamie K. Norris (original script and analysis).
# Revised 22 Dec 2026 with the assistance of Claude (Anthropic). The original commands are unchanged and still give the numbers they always gave ("as before").
# Added: (1) the GFF3 is an argument (default: the old file name); (2) the temporary files go to a temporary folder and are removed;
#        (3) a second count, "nested genes handled", printed beside the first (see below); (4) this header.
#
# Usage:  bash supplementary_material_2.sh [ANNOTATION.gff3]
#
# "as before":  genes are sorted by sequence and start; the gap of a gene is its start minus the end of the PREVIOUS GENE IN THE LIST, kept when > 0.
# "nested genes handled":  the same, but measured from the LARGEST END SEEN SO FAR on that sequence. The two differ only where a short gene lies inside a longer one:
#     "as before" then measures the next gap from the end of the short gene, which overstates it. Use the second number if the text says "distance to the nearest gene on the left".
# SD is the population SD (divided by n), as in the original.
# Final annotation (SN3v2_curated.gff3, 8,104 genes): as before 6,782 gaps, mean 4,763.52, SD 10,650.5, median 2,120;
#                                                      nested genes handled 6,745 gaps, mean 4,545.4, SD 10,453.5, median 2,045.

gff=${1:-SN3_V2_ANNOTATION_NUCLEAR.gff3}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

grep -P "\tgene\t" "$gff" | awk 'BEGIN{OFS="\t"} {print $1, $4-1, $5}' > $tmp/genes_tmp.bed
sort -k1,1 -k2,2n $tmp/genes_tmp.bed > $tmp/genes.sorted.tmp.bed

summarize() {   # reads one gap per line, prints the four numbers
  sort -n | awk -v label="$1" '
  {
    a[c++] = $1;
    sum += $1;
    sumsq += $1*$1;
  }
  END {
    mean = sum/c;
    sd = sqrt((sumsq/c) - (mean*mean));
    if (c % 2) {
      median = a[int(c/2)];
    } else {
      median = (a[c/2-1] + a[c/2]) / 2;
    }
    print label;
    print "Count:  " c;
    print "Mean:   " mean;
    print "SD:     " sd;
    print "Median: " median;
  }'
}

# as before (the original awk code)
awk '
BEGIN { OFS="\t"; prev_chr=""; prev_end=-1 }
{
  chr=$1; start=$2; end=$3

  if (chr == prev_chr) {
    gap = start - prev_end
    if (gap > 0) print gap
  }

  prev_chr = chr
  prev_end = end
}
' $tmp/genes.sorted.tmp.bed > $tmp/intergenic_lengths.txt
summarize "== as before (gap to the end of the previous gene in the list)" < $tmp/intergenic_lengths.txt

# nested genes handled: the same code with the running maximum of the ends
awk '
BEGIN { OFS="\t"; prev_chr=""; max_end=-1 }
{
  chr=$1; start=$2; end=$3

  if (chr == prev_chr) {
    gap = start - max_end
    if (gap > 0) print gap
    if (end > max_end) max_end = end
  } else {
    max_end = end
  }

  prev_chr = chr
}
' $tmp/genes.sorted.tmp.bed | summarize "== nested genes handled (gap to the largest end so far)"
