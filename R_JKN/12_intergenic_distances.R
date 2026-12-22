#!/usr/bin/env Rscript
# 12_intergenic_distances.R -- intergenic distances between neighboring genes: count, mean, SD, median.  Base R only.
# R version of supplementary_material_2.sh by Jamie K. Norris (Supplementary_Material_Scripts_JKN/; grep/awk), with a second, stricter count beside it.
#
# Usage:  Rscript R/12_intergenic_distances.R SN3v2_curated.gff3 [OUT_gaps.tsv]
#
# Method 1, "as in supplementary_material_2.sh": the gene lines are sorted by sequence and start; for each gene the gap to the END OF THE PREVIOUS GENE IN THE LIST is
#   start0 - previous_end (BED coordinates); only gaps > 0 are kept (genes that touch or overlap the previous one give no gap).
#   Mean, median and the population SD (divided by n, as the awk code does) are printed.
# Method 2, "nested genes handled": identical, except that the gap is measured from the LARGEST END SEEN SO FAR on that sequence. This differs from method 1 when a
#   short gene lies inside a longer one: method 1 then measures the next gap from the end of the short gene and overstates it.
# The two results are printed side by side; report the one that matches the definition used in the text (method 2 is the one that is correct for "distance to the
#   nearest gene on the left").

args <- commandArgs(TRUE); if (!length(args) %in% 1:2) stop("usage: Rscript 12_intergenic_distances.R GFF3 [OUT_gaps.tsv]")
x <- readLines(args[1], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE)); g <- m[m[, 3] == "gene", , drop = FALSE]
d <- data.frame(seq = g[, 1], s0 = as.numeric(g[, 4]) - 1, e = as.numeric(g[, 5]), stringsAsFactors = FALSE)
d <- d[order(d$seq, d$s0, d$e, method = "radix"), ]
stats <- function(v) c(count = length(v), mean = mean(v), sd = sqrt(mean(v^2) - mean(v)^2), median = median(v))
gaps1 <- gaps2 <- numeric(); n_overlap1 <- n_overlap2 <- 0L; rows <- list()
for (sq in unique(d$seq)) {
  z <- d[d$seq == sq, ]; n <- nrow(z); if (n < 2) next
  gA <- z$s0[-1] - z$e[-n]; gB <- z$s0[-1] - cummax(z$e)[-n]
  n_overlap1 <- n_overlap1 + sum(gA <= 0); n_overlap2 <- n_overlap2 + sum(gB <= 0)
  gaps1 <- c(gaps1, gA[gA > 0]); gaps2 <- c(gaps2, gB[gB > 0]); rows[[sq]] <- data.frame(seq = sq, gene_start0 = z$s0[-1], gap_method1 = gA, gap_method2 = gB)
}
r <- rbind(`method 1 (as in the shell script)` = stats(gaps1), `method 2 (nested genes handled)` = stats(gaps2))
cat("genes:", nrow(d), "| sequences:", length(unique(d$seq)), "\n")
cat(sprintf("%-34s count %6d | mean %.6g | SD %.6g | median %.6g | neighbours with no gap (touching/overlapping): %d\n", rownames(r)[1], r[1, 1], r[1, 2], r[1, 3], r[1, 4], n_overlap1))
cat(sprintf("%-34s count %6d | mean %.6g | SD %.6g | median %.6g | neighbours with no gap (touching/overlapping): %d\n", rownames(r)[2], r[2, 1], r[2, 2], r[2, 3], r[2, 4], n_overlap2))
if (length(args) == 2) write.table(do.call(rbind, rows), args[2], sep = "\t", quote = FALSE, row.names = FALSE)
