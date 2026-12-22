#!/usr/bin/env Rscript
# 04_gene_statistics.R -- the annotation rows of Table 3, computed from the GFF3 alone.  Base R only.
#
# Usage:  Rscript R/04_gene_statistics.R SN3v2_curated.gff3 [AGAT_STATS.txt]
#   With an AGAT statistics file (agat_sp_statistics.pl --gff GFF3 -o AGAT_STATS.txt; AGAT v1.5.1 gave the published numbers) every row is
#   compared with AGAT's number and the script prints "same" or "DIFFERENT".
#
# Definitions (the ones AGAT uses, which the manuscript cites):
#   mean gene length          total length of ALL genes (protein-coding, ncRNA, tRNA, rRNA) / number of genes
#   exons                     exons of mRNAs only;  mean exon length = their total length / their number
#   5' / 3' UTR               the exon bases of an mRNA outside the CDS span, on the 5' / 3' side; one UTR per mRNA that has any;
#                             mean UTR length = total UTR bases / number of mRNAs with that UTR
#   mean exons per CDS        CDS pieces / mRNAs;   longest CDS = largest sum of the CDS pieces of one mRNA
#   mean protein length       mean CDS length / 3 (counts the stop symbol, as for SN3.e1)
# AGAT prints its means rounded to whole numbers (one decimal for the exons per CDS); the script gives both.

args <- commandArgs(TRUE); if (!length(args) %in% 1:2) stop("usage: Rscript 04_gene_statistics.R GFF3 [AGAT_STATS.txt]")
x <- readLines(args[1], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE))
attr_of <- function(a, k) { hit <- grepl(paste0("(^|;)", k, "="), a); o <- rep(NA_character_, length(a)); o[hit] <- sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit]); o }
typ <- m[, 3]; id <- attr_of(m[, 9], "ID"); par <- attr_of(m[, 9], "Parent"); s <- as.integer(m[, 4]); e <- as.integer(m[, 5]); len <- e - s + 1L
half_up <- function(v) floor(v + 0.5)
gene <- typ == "gene"; ntx <- c(mRNA = sum(typ == "mRNA"), ncRNA = sum(typ == "ncRNA"), tRNA = sum(typ == "tRNA"), rRNA = sum(typ == "rRNA"))
stopifnot(sum(ntx) == sum(gene))
mr <- which(typ == "mRNA"); ex <- split(which(typ == "exon"), par[typ == "exon"]); cd <- split(which(typ == "CDS"), par[typ == "CDS"])
ex_m <- unlist(ex[id[mr]], use.names = FALSE)
utr <- t(vapply(mr, function(k) {
  E <- ex[[id[k]]]; C <- cd[[id[k]]]; lo <- min(s[C]); hi <- max(e[C]); minus <- m[k, 7] == "-"
  below <- sum(pmax(0L, pmin(e[E], lo - 1L) - s[E] + 1L)); above <- sum(pmax(0L, e[E] - pmax(s[E], hi + 1L) + 1L))
  c(five = if (minus) above else below, three = if (minus) below else above, cds = sum(len[C]), npieces = length(C))
}, c(five = 0, three = 0, cds = 0, npieces = 0)))
rows <- data.frame(row = character(), value = numeric(), exact = numeric(), stringsAsFactors = FALSE)
add <- function(r, exact, rounded = half_up(exact)) rows[nrow(rows) + 1, ] <<- list(r, rounded, exact)
add("No. of genes", sum(gene)); add("Protein-coding genes", ntx[["mRNA"]]); add("ncRNA genes", ntx[["ncRNA"]]); add("rRNA genes", ntx[["rRNA"]]); add("Predicted tRNAs", ntx[["tRNA"]])
add("Mean gene length", sum(len[gene]) / sum(gene)); add("Longest gene", max(len[gene]))
add("Mean exon length", sum(len[ex_m]) / length(ex_m)); add("Mean 5' UTR length", sum(utr[, "five"]) / sum(utr[, "five"] > 0)); add("Mean 3' UTR length", sum(utr[, "three"]) / sum(utr[, "three"] > 0))
add("Mean exons per CDS", sum(utr[, "npieces"]) / length(mr), round(sum(utr[, "npieces"]) / length(mr), 1)); add("Longest CDS", max(utr[, "cds"]))
add("Mean protein length (aa, with stop)", mean(utr[, "cds"]) / 3)
extra <- c("5' UTRs (mRNAs with one)" = sum(utr[, "five"] > 0), "3' UTRs (mRNAs with one)" = sum(utr[, "three"] > 0), "exons of mRNAs" = length(ex_m))
rows$value <- as.numeric(rows$value); print(rows, row.names = FALSE, digits = 12); cat("\n"); print(extra)

if (length(args) == 2) {                                                                             # compare with AGAT
  ag <- readLines(args[2], warn = FALSE); sec <- NA; val <- list()
  for (l in ag) { h <- regmatches(l, regexec("^-+ (\\w+) -+$", trimws(l)))[[1]]; if (length(h)) { sec <- h[2]; next }
    mm <- regmatches(l, regexec("^(\\S.*?)\\s{2,}(-?[0-9.]+)\\s*$", trimws(l, "right")))[[1]]; if (length(mm) && !is.na(sec)) val[[paste(sec, sub("\\s*\\(bp\\)", "", mm[2]))]] <- as.numeric(mm[3]) }
  g <- function(k) val[[k]]
  ref <- c("No. of genes" = g("mrna Number of gene") + g("ncrna Number of gene") + g("trna Number of gene") + g("rrna Number of gene"), "Protein-coding genes" = g("mrna Number of gene"),
           "ncRNA genes" = g("ncrna Number of gene"), "rRNA genes" = g("rrna Number of gene"), "Predicted tRNAs" = g("trna Number of gene"),
           "Mean gene length" = half_up((g("mrna Total gene length") + g("ncrna Total gene length") + g("trna Total gene length") + g("rrna Total gene length")) /
                                          (g("mrna Number of gene") + g("ncrna Number of gene") + g("trna Number of gene") + g("rrna Number of gene"))),
           "Longest gene" = max(g("mrna Longest gene"), g("ncrna Longest gene"), g("trna Longest gene"), g("rrna Longest gene")),
           "Mean exon length" = g("mrna mean exon length"), "Mean 5' UTR length" = g("mrna mean five_prime_utr length"), "Mean 3' UTR length" = g("mrna mean three_prime_utr length"),
           "Mean exons per CDS" = g("mrna mean exons per cds"), "Longest CDS" = g("mrna Longest cds"))
  cat("\nComparison with", args[2], "\n"); ok <- TRUE
  for (r in names(ref)) { mine <- rows$value[rows$row == r]; same <- isTRUE(all.equal(mine, ref[[r]], tolerance = 1e-9)); ok <- ok && same
    cat(sprintf("  %-26s this script %-10s AGAT %-10s %s\n", r, format(mine), format(ref[[r]]), if (same) "same" else "DIFFERENT")) }
  cat("RESULT:", if (ok) "all rows equal AGAT\n" else "CHECK\n")
}
