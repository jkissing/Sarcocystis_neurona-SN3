#!/usr/bin/env Rscript
# 05_splice_sites.R -- Supplementary Table 6: donor|acceptor dinucleotides of the unique annotated introns.  Base R only.
#
# Usage:  Rscript R/05_splice_sites.R SN3v2_curated.gff3 SN3v2_genome.fsa OUT.tsv
#
# Method (the one of supplementary_material_1.R by Jamie K. Norris, Supplementary_Material_Scripts_JKN/): the introns are the gaps between consecutive exons of every
# transcript (mRNA, ncRNA, tRNA, rRNA); identical introns (same sequence, start, end, strand) are counted once; donor = first 2 nt of the intron,
# acceptor = last 2 nt, read on the transcript strand.  Output: one row per donor|acceptor pair with its count.
# Expected on the final files (22 Dec 2026): 33,255 unique introns; GT|AG 32,799; GC|AG 434 (GC donors 1.31%).

args <- commandArgs(TRUE); if (length(args) != 3) stop("usage: Rscript 05_splice_sites.R GFF3 GENOME_FASTA OUT.tsv")
fa <- readLines(args[2], warn = FALSE); h <- which(startsWith(fa, ">")); end <- c(h[-1] - 1L, length(fa))
genome <- setNames(vapply(seq_along(h), function(k) toupper(paste(fa[(h[k] + 1L):end[k]], collapse = "")), ""), sub("^>(\\S+).*", "\\1", fa[h])); rm(fa)
x <- readLines(args[1], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE))
attr_of <- function(a, k) { hit <- grepl(paste0("(^|;)", k, "="), a); o <- rep(NA_character_, length(a)); o[hit] <- sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit]); o }
id <- attr_of(m[, 9], "ID"); par <- attr_of(m[, 9], "Parent")
tx_type <- setNames(m[m[, 3] %in% c("mRNA", "ncRNA", "tRNA", "rRNA"), 3], id[m[, 3] %in% c("mRNA", "ncRNA", "tRNA", "rRNA")])
ex <- which(m[, 3] == "exon"); d <- data.frame(p = par[ex], chrom = m[ex, 1], s = as.integer(m[ex, 4]), e = as.integer(m[ex, 5]), strand = m[ex, 7], stringsAsFactors = FALSE)
d <- d[order(d$p, d$s), ]; same <- d$p[-1] == d$p[-nrow(d)]
ints <- data.frame(chrom = d$chrom[-nrow(d)][same], s = d$e[-nrow(d)][same] + 1L, e = d$s[-1][same] - 1L, strand = d$strand[-nrow(d)][same], p = d$p[-nrow(d)][same], stringsAsFactors = FALSE)
multi <- table(tx_type[unique(ints$p)])
ints <- ints[!duplicated(ints[, c("chrom", "s", "e", "strand")]), ]
rc <- function(v) vapply(strsplit(chartr("ACGTN", "TGCAN", v), ""), function(z) paste(rev(z), collapse = ""), "")
first <- substring(genome[ints$chrom], ints$s, ints$s + 1L); last <- substring(genome[ints$chrom], ints$e - 1L, ints$e)
pair <- ifelse(ints$strand == "+", paste0(first, "|", last), paste0(rc(last), "|", rc(first)))
tab <- sort(table(pair), decreasing = TRUE); res <- data.frame(donor_acceptor = names(tab), count = as.integer(tab))
write.table(res, args[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("transcripts with >= 2 exons:", paste(names(multi), multi, collapse = ", "), "\n")
cat("unique introns:", nrow(ints), "\n"); cat("GT|AG", tab[["GT|AG"]], " GC|AG", tab[["GC|AG"]], " GC donors: ", sprintf("%.2f%%", 100 * sum(tab[startsWith(names(tab), "GC")]) / sum(tab)), "\n")
print(head(res, 12), row.names = FALSE)
