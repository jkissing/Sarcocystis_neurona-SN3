#!/usr/bin/env Rscript
# 03_check_proteins.R -- rebuild every protein from the GFF3 + genome and compare it with the protein FASTA.  Base R only.
#
# Usage:  Rscript R/03_check_proteins.R SN3v2_curated.gff3 SN3v2_genome.fsa SN3v2_proteins.faa
#
# For every mRNA: the CDS pieces are cut from the genome, joined (reverse-complemented on the minus strand), the phase of the first piece is
# removed, the standard genetic code (NCBI table 1) is applied, and the result is compared with the FASTA record of the gene's locus tag
# (trailing stop symbols ignored). A protein that differs only by ONE extra residue at the end where the CDS ends in an incomplete codon is counted
# separately: NCBI's translation adds that residue for a dangling 2-base codon, and the released FASTA has it.
# Expected on the final files (22 Dec 2026): 6,602 mRNAs; 6,595 identical; 7 identical except the dangling-codon residue; 0 different.

args <- commandArgs(TRUE); if (length(args) != 3) stop("usage: Rscript 03_check_proteins.R GFF3 GENOME_FASTA PROTEINS_FASTA")
bases <- c("T", "C", "A", "G"); codons <- character()
for (a in bases) for (b in bases) for (c in bases) codons <- c(codons, paste0(a, b, c))
CODE <- setNames(strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]], codons)
translate <- function(s) { n <- nchar(s) %/% 3L; if (n == 0L) return(""); cd <- substring(s, seq(1L, by = 3L, length.out = n), seq(3L, by = 3L, length.out = n)); a <- CODE[cd]; a[is.na(a)] <- "X"; paste(a, collapse = "") }
revcomp <- function(s) paste(rev(strsplit(chartr("ACGTacgtN", "TGCAtgcaN", s), "")[[1]]), collapse = "")

read_fasta <- function(f) { x <- readLines(f, warn = FALSE); h <- which(startsWith(x, ">")); end <- c(h[-1] - 1L, length(x))
  s <- vapply(seq_along(h), function(k) paste(x[(h[k] + 1L):end[k]], collapse = ""), ""); setNames(s, sub("^>(\\S+).*", "\\1", x[h])) }
genome <- toupper(read_fasta(args[2])); prot <- sub("\\*+$", "", read_fasta(args[3]))
x <- readLines(args[1], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE))
attr_of <- function(a, k) { hit <- grepl(paste0("(^|;)", k, "="), a); o <- rep(NA_character_, length(a)); o[hit] <- sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit]); o }
id <- attr_of(m[, 9], "ID"); par <- attr_of(m[, 9], "Parent")
gene_tag <- setNames(attr_of(m[m[, 3] == "gene", 9], "locus_tag"), id[m[, 3] == "gene"])
mr <- which(m[, 3] == "mRNA"); cds <- split(which(m[, 3] == "CDS"), par[m[, 3] == "CDS"])
exact <- dang <- bad <- 0L; examples <- character()
for (k in mr) {
  cl <- cds[[id[k]]]; a <- as.integer(m[cl, 4]); b <- as.integer(m[cl, 5]); ph <- as.integer(m[cl, 8]); o <- order(a)
  s <- paste(substring(genome[[m[k, 1]]], a[o], b[o]), collapse = "")
  if (m[k, 7] == "-") { s <- revcomp(s); phase <- ph[o[length(o)]] } else phase <- ph[o[1]]
  s <- substring(s, phase + 1L); p <- sub("\\*+$", "", translate(s)); rem <- nchar(s) %% 3L
  tag <- gene_tag[[par[k]]]; ref <- prot[[tag]]
  if (identical(p, ref)) exact <- exact + 1L
  else if (rem != 0L && identical(p, substr(ref, 1, nchar(p))) && nchar(ref) - nchar(p) <= 1L) dang <- dang + 1L
  else { bad <- bad + 1L; if (length(examples) < 5) examples <- c(examples, sprintf("%s (%d vs %d aa)", tag, nchar(p), nchar(ref))) }
}
cat("mRNAs:", length(mr), "| proteins in FASTA:", length(prot), "\n")
cat("identical:", exact, "| identical except the NCBI dangling-codon residue:", dang, "| different:", bad, "\n")
if (length(examples)) cat("examples of differences:", examples, "\n")
cat("RESULT:", if (bad == 0 && length(prot) == length(mr)) "PASS" else "CHECK", "\n")
