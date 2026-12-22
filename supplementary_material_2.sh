#!/usr/bin/bash
grep -P "\tgene\t" SN3_V2_ANNOTATION_NUCLEAR.gff3 | awk 'BEGIN{OFS="\t"} {print $1, $4-1, $5}' > genes_tmp.bed
sort -k1,1 -k2,2n genes_tmp.bed > genes.sorted.tmp.bed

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
' genes.sorted.tmp.bed > intergenic_lengths.txt

sort -n intergenic_lengths.txt | awk '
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
  print "Count:  " c;
  print "Mean:   " mean;
  print "SD:     " sd;
  print "Median: " median;
}'

