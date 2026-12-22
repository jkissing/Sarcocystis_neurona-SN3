#!/usr/bin/env Rscript
# 02_gff3_to_feature_table.R -- the final GFF3 as an NCBI 5-column feature table (.tbl) for table2asn.  Base R only.
#
# Usage:  Rscript R/02_gff3_to_feature_table.R SN3v2_curated.gff3 SN3v2_genome.tbl
#
# Written for the SN3_V2 layout (gene -> mRNA / ncRNA / tRNA / rRNA -> exon [+ CDS]); it stops on anything else.  Rules:
#   * one ">Feature <seqid>" block per sequence that has features, in the order of the ##sequence-region lines; genes sorted by start;
#   * each gene is followed by its transcript (mRNA then CDS, or the RNA feature); minus-strand features list the 5' end first;
#   * CDS: codon_start = phase of the first CDS line + 1; 5' partial when codon_start > 1, 3' partial when (length - (codon_start - 1)) is not
#     a multiple of 3; the same partial flags go on the gene and the mRNA;
#   * qualifiers: locus_tag (all), product, note (GFF3 Note, on the mRNA only), ncRNA_class, codon_start, protein_id = gnl|SN3V2|<CDS ID>
#     (what table2asn builds from the GFF3; without it NCBI's discrepancy report has a FATAL MISSING_PROTEIN_ID item).
# Check (done on 2026-12-22): table2asn on FASTA + this .tbl gives exactly the same GenBank flat file as FASTA + the GFF3 (0 differing lines).

args <- commandArgs(TRUE); if (length(args) != 2) stop("usage: Rscript 02_gff3_to_feature_table.R GFF3 OUT.tbl")
x <- readLines(args[1], warn = FALSE)
seq_order <- sub("^##sequence-region\\s+(\\S+).*", "\\1", x[startsWith(x, "##sequence-region")])
body <- !(startsWith(x, "#") | !nzchar(x)); m <- do.call(rbind, strsplit(x[body], "\t", fixed = TRUE)); stopifnot(ncol(m) == 9)
esc <- list(c("%", "%25"), c(",", "%2C"), c(";", "%3B"), c("=", "%3D"), c("&", "%26"), c("\t", "%09"), c("\n", "%0A"), c("\r", "%0D"))
dec <- function(v) { for (p in rev(esc)) v <- gsub(p[2], p[1], v, fixed = TRUE); v }                        # GFF3 escapes -> text (% last)
attr_of <- function(a, k) { hit <- grepl(paste0("(^|;)", k, "="), a); o <- rep(NA_character_, length(a)); o[hit] <- dec(sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit])); o }
typ <- m[, 3]; id <- attr_of(m[, 9], "ID"); par <- attr_of(m[, 9], "Parent")
RNA <- c("mRNA", "ncRNA", "tRNA", "rRNA"); stopifnot(all(typ %in% c("gene", RNA, "exon", "CDS")))
s <- as.integer(m[, 4]); e <- as.integer(m[, 5]); strand <- m[, 7]
gi <- which(typ == "gene"); ti <- which(typ %in% RNA)
stopifnot(all(par[ti] %in% id[gi]), identical(as.integer(table(factor(par[ti], levels = id[gi]))), rep(1L, length(gi))))   # one transcript per gene
ordered <- function(a, b, st) {                                                                             # 5'->3' intervals as a two-column matrix
  o <- order(a); a <- a[o]; b <- b[o]
  if (st == "-") cbind(rev(b), rev(a)) else cbind(a, b)
}
feature <- function(iv, ftype, p5 = FALSE, p3 = FALSE) {
  n <- nrow(iv); sa <- paste0(ifelse(seq_len(n) == 1 & p5, "<", ""), iv[, 1]); sb <- paste0(ifelse(seq_len(n) == n & p3, ">", ""), iv[, 2])
  ifelse(seq_len(n) == 1, paste(sa, sb, ftype, sep = "\t"), paste(sa, sb, sep = "\t"))
}
q <- function(k, v) paste0("\t\t\t", k, "\t", v)
exons <- split(seq_along(typ)[typ == "exon"], par[typ == "exon"]); cdss <- split(seq_along(typ)[typ == "CDS"], par[typ == "CDS"])
lines <- character()
for (sq in seq_order) {
  g <- gi[m[gi, 1] == sq]; if (!length(g)) next
  g <- g[order(s[g], -e[g])]; lines <- c(lines, paste0(">Feature ", sq))
  for (k in g) {
    t <- ti[par[ti] == id[k]]; tag <- attr_of(m[k, 9], "locus_tag"); st <- strand[k]; tt <- typ[t]
    p5 <- p3 <- FALSE; cs <- 1L; cid <- NA
    if (tt == "mRNA") {
      cd <- cdss[[id[t]]]; ph <- as.integer(m[cd, 8]); cs0 <- if (st == "+") ph[which.min(s[cd])] else ph[which.max(s[cd])]; cs <- cs0 + 1L
      p5 <- cs > 1L; p3 <- (sum(e[cd] - s[cd] + 1L) - (cs - 1L)) %% 3L != 0L; cid <- id[cd[1]]
    }
    lines <- c(lines, feature(ordered(s[k], e[k], st), "gene", p5, p3), q("locus_tag", tag))
    ex <- exons[[id[t]]]; prod <- attr_of(m[t, 9], "product"); note <- attr_of(m[t, 9], "Note")
    if (tt == "mRNA") {
      cd <- cdss[[id[t]]]
      lines <- c(lines, feature(ordered(s[ex], e[ex], st), "mRNA", p5, p3), q("product", prod), if (!is.na(note)) q("note", note), q("locus_tag", tag),
                 feature(ordered(s[cd], e[cd], st), "CDS", p5, p3), q("product", prod), if (cs > 1L) q("codon_start", cs), q("protein_id", paste0("gnl|SN3V2|", cid)), q("locus_tag", tag))
    } else {
      lines <- c(lines, feature(ordered(s[ex], e[ex], st), tt), if (!is.na(prod)) q("product", prod), if (tt == "ncRNA") q("ncRNA_class", attr_of(m[t, 9], "ncRNA_class")),
                 if (!is.na(note)) q("note", note), q("locus_tag", tag))
    }
  }
}
con <- file(args[2], "wb"); writeLines(lines, con, sep = "\n", useBytes = TRUE); close(con)
cnt <- table(typ[!typ %in% c("exon", "CDS")]); cat(args[2], ":", length(lines), "lines;", paste(names(cnt), cnt, collapse = ", "), "\n")
