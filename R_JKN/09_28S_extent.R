#!/usr/bin/env Rscript
# 09_28S_extent.R -- where would a full-length 28S rRNA sit on the rRNA contig?  Independent check of the annotated 18S / 5.8S / 28S extents.
#
# Usage:  Rscript R/09_28S_extent.R SN3v2_genome.fsa SN3v2_curated.gff3 REFSEQ_rna_from_genomic.fna.gz OUTDIR
#   REFSEQ_rna_from_genomic.fna.gz  the RNA sequences of the T. gondii ME49 RefSeq assembly GCF_000006565.2 (NCBI; rna_from_genomic.fna.gz).
#                                   Used: 28S TGME49_461480 (3,481 bp), 18S TGME49_457330 (1,740 bp), 5.8S TGME49_457340 (158 bp); the 18S and 5.8S are
#                                   positive controls (their SN3 extents are not in question).
#   Needs minimap2 on the PATH (pixi environment "figures").  Base R otherwise.
#
# Each reference is aligned to the contig with minimap2 (-x asm20, and the more sensitive -x asm20 -k 13 -w 5). The "implied" extent assumes that the
# unaligned reference ends continue in SN3 without indels: start = aligned start - unaligned 5' bases of the reference, end = aligned end + unaligned 3' bases.
# Result of 18 Dec 2026 (basis of the extension 7,916-11,198 -> 7,895-11,441): the 28S implied extent is about 7,894-11,444; barrnap 1.10.5 (Rafeed Turjya) gives
# 7,895-11,441; the controls reproduce the annotated 18S (4,003-5,811) and 5.8S (6,842-6,996).

args <- commandArgs(TRUE); if (length(args) != 4) stop("usage: Rscript 09_28S_extent.R GENOME GFF3 REFSEQ_RNA.fna.gz OUTDIR")
if (!nzchar(Sys.which("minimap2"))) stop("minimap2 is not on the PATH")
od <- args[4]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
x <- readLines(args[2], warn = FALSE); m <- do.call(rbind, strsplit(x[!(startsWith(x, "#") | !nzchar(x))], "\t", fixed = TRUE)); r <- m[m[, 3] == "rRNA", , drop = FALSE]
r <- data.frame(contig = r[, 1], start = as.integer(r[, 4]), end = as.integer(r[, 5]), name = sub(" rRNA$", "", sub(".*product=([^;]*).*", "\\1", r[, 9])), stringsAsFactors = FALSE)
stopifnot(length(unique(r$contig)) == 1); ctg <- r$contig[1]
fasta_records <- function(lines) { h <- which(startsWith(lines, ">")); end <- c(h[-1] - 1L, length(lines)); list(h = lines[h], s = vapply(seq_along(h), function(k) paste(lines[(h[k] + 1L):end[k]], collapse = ""), "")) }
g <- fasta_records(readLines(args[1], warn = FALSE)); j <- which(sub("^>(\\S+).*", "\\1", g$h) == ctg); stopifnot(length(j) == 1)
writeLines(c(paste0(">", ctg), g$s[j]), file.path(od, "contig.fa")); rm(g)
ref <- fasta_records(readLines(gzfile(args[3]), warn = FALSE)); ids <- c(`28S` = "TGME49_461480", `18S` = "TGME49_457330", `5.8S` = "TGME49_457340")
keep <- sapply(ids, function(i) which(grepl(i, ref$h, fixed = TRUE))[1]); stopifnot(!anyNA(keep))
writeLines(unlist(lapply(names(ids), function(n) c(paste0(">", n, "_", ids[[n]]), ref$s[keep[[n]]]))), file.path(od, "ref_rRNA.fa"))
for (mode in list(c("asm20"), c("asm20", "-k", "13", "-w", "5"))) {
  tag <- gsub("[ -]", "", paste(mode, collapse = "")); paf <- file.path(od, paste0("ref_vs_contig_", tag, ".paf"))
  st <- system2("minimap2", c("-x", mode, "-c", "-t", "2", shQuote(file.path(od, "contig.fa")), shQuote(file.path(od, "ref_rRNA.fa"))), stdout = paf, stderr = file.path(od, paste0("minimap2_", tag, ".log")))
  stopifnot(identical(st, 0L)); cat("\n== minimap2 -x", paste(mode, collapse = " "), "\n")
  p <- read.table(paf, sep = "\t", quote = "", comment.char = "", fill = TRUE, stringsAsFactors = FALSE)[, 1:11]
  names(p) <- c("ref", "ref_len", "ref_start", "ref_end", "strand", "tname", "tlen", "t_start", "t_end", "matches", "aln_len")
  p$ref <- sub("_.*", "", p$ref); p$SN3_start <- p$t_start + 1L; p$SN3_end <- p$t_end
  p$implied_start <- ifelse(p$strand == "+", p$t_start + 1L - p$ref_start, p$t_start + 1L - (p$ref_len - p$ref_end))
  p$implied_end <- ifelse(p$strand == "+", p$t_end + (p$ref_len - p$ref_end), p$t_end + p$ref_start); p$implied_length <- p$implied_end - p$implied_start + 1L
  p$identity_pct <- round(100 * p$matches / p$aln_len, 1); p$ref_start <- p$ref_start + 1L
  print(p[order(p$ref, p$SN3_start), c("ref", "ref_len", "ref_start", "ref_end", "strand", "SN3_start", "SN3_end", "aln_len", "identity_pct", "implied_start", "implied_end", "implied_length")], row.names = FALSE)
}
cat("\nannotated in the GFF3:\n"); print(transform(r, length = end - start + 1L)[order(r$start), ], row.names = FALSE)
