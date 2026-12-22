#!/usr/bin/env Rscript
# 06_product_classes.R -- the product-name classes quoted in the Results, counted on the mRNA lines of the GFF3.  Base R only.
#
# Usage:  Rscript R/06_product_classes.R SN3v2_curated.gff3
#
# Definitions (the Methods' rule: "hypothetical" = no function and no orthogroup; "conserved" = no function, orthogroup outside S. neurona):
#   uncharacterized/unknown  name contains "uncharacterized" or "unknown function"
#   conserved                name ends in "conserved protein" (and is not in the class above)
#   hypothetical             name ends in "hypothetical protein" (and is not in the class above)
#   named                    every other name
#   signal peptide / transmembrane   the "... domain-containing" forms of the conserved and hypothetical names
# Expected on the final files (22 Dec 2026): 6,602 genes; named 4,403; uncharacterized 188; conserved 607; hypothetical 1,404;
# signal peptide 77, transmembrane 148, both 21; exactly "conserved protein" 505.

args <- commandArgs(TRUE); if (length(args) != 1) stop("usage: Rscript 06_product_classes.R GFF3")
x <- readLines(args[1], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE)); m <- m[m[, 3] == "mRNA", , drop = FALSE]
esc <- list(c("%", "%25"), c(",", "%2C"), c(";", "%3B"), c("=", "%3D"), c("&", "%26"), c("\t", "%09"))
p <- sub(".*(^|;)product=([^;]*).*", "\\2", m[, 9]); for (e in rev(esc)) p <- gsub(e[2], e[1], p, fixed = TRUE)
unch <- grepl("uncharacterized", p, fixed = TRUE) | grepl("unknown function", p, fixed = TRUE)
cons <- !unch & endsWith(p, "conserved protein"); hyp <- !unch & !cons & endsWith(p, "hypothetical protein"); named <- !(unch | cons | hyp)
dom <- endsWith(p, "conserved protein") | endsWith(p, "hypothetical protein")
both <- dom & startsWith(p, "signal peptide and transmembrane domain-containing")
sp <- dom & !both & startsWith(p, "signal peptide domain-containing"); tm <- dom & !both & startsWith(p, "transmembrane domain-containing")
n <- length(p); pct <- function(v) sprintf("%6d  (%.1f%%)", sum(v), 100 * sum(v) / n)
cat(sprintf("%-26s %6d\n", "genes (mRNAs)", n))
for (k in c("named", "uncharacterized/unknown", "conserved", "hypothetical")) cat(sprintf("%-26s %s\n", k, pct(list(named = named, `uncharacterized/unknown` = unch, conserved = cons, hypothetical = hyp)[[k]])))
cat(sprintf("%-26s %6d\n%-26s %6d\n%-26s %6d\n%-26s %6d\n%-26s %6d\n", "signal peptide", sum(sp), "transmembrane", sum(tm), "both", sum(both), "exactly 'conserved protein'", sum(p == "conserved protein"), "distinct names", length(unique(p))))
