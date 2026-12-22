#!/usr/bin/env Rscript
# 07_gffcompare_table.R -- Supplementary Table 5: SN3_V2 annotation compared with the SN3.e1 annotation projected onto SN3_V2.  Base R only.
#
# Usage:
#   Rscript R/07_gffcompare_table.R liftoff SN3e1.gff SN3e1_genome.fa SN3v2_genome.fa OUTDIR [THREADS]
#         projects the SN3.e1 annotation onto the SN3_V2 genome with Liftoff (default mode; v1.6.3) -> OUTDIR/liftoff_SN3e1_to_SN3v2.gff3
#   Rscript R/07_gffcompare_table.R compare REFERENCE.gff3 QUERY.gff3 OUTPREFIX
#         gffcompare -r REFERENCE -o OUTPREFIX QUERY  (v0.12.10), then the table below for OUTPREFIX.stats
#   Rscript R/07_gffcompare_table.R table STATS_FILE [STATS_FILE ...]
#         only reads existing gffcompare .stats files and prints the quantities of Supplementary Table 5
# The reference of the table is the Liftoff projection, the query is the SN3_V2 GFF3.  Needs liftoff and gffcompare on the PATH (pixi environment "annot").
# Values of the final annotation (run of 11 Dec 2026; later changes touch no transcript, exon or intron):
#   reference exons 43,537, query exons 41,360; reference introns 36,517, query introns 33,255; reference transcripts 7,020 in 6,990 loci,
#   query 8,104 in 7,994 loci; matching intron chains 1,474, transcripts 1,589, loci 1,587; base level 85.7/72.0, exon 59.4/62.5, intron 70.8/77.8,
#   intron chain 24.8/27.2, transcript 22.6/19.6, locus 22.7/19.9 (sensitivity/precision, %).

args <- commandArgs(TRUE); if (length(args) < 2) stop("usage: see the header of 07_gffcompare_table.R")
mode <- args[1]
sh <- function(cmd, a) { st <- system2(cmd, a); if (!identical(st, 0L)) stop(cmd, " failed (exit status ", st, ")") }
parse_stats <- function(path) {
  t <- paste(readLines(path, warn = FALSE), collapse = "\n"); one <- function(rx, i = 1) as.numeric(regmatches(t, regexec(rx, t))[[1]][i + 1])
  v <- c(q_tx = one("Query mRNAs :\\s+(\\d+) in"), q_loci = one("Query mRNAs :\\s+\\d+ in\\s+(\\d+) loci"), q_chain = one("Query mRNAs :[^(]*\\((\\d+) multi-exon"),
         r_tx = one("Reference mRNAs :\\s+(\\d+) in"), r_loci = one("Reference mRNAs :\\s+\\d+ in\\s+(\\d+) loci"), r_chain = one("Reference mRNAs :[^(]*\\((\\d+) multi-exon"),
         m_chain = one("Matching intron chains:\\s+(\\d+)"), m_tx = one("Matching transcripts:\\s+(\\d+)"), m_locus = one("Matching loci:\\s+(\\d+)"),
         r_exon = one("Missed exons:\\s+\\d+/(\\d+)"), q_exon = one("Novel exons:\\s+\\d+/(\\d+)"), r_intron = one("Missed introns:\\s+\\d+/(\\d+)"), q_intron = one("Novel introns:\\s+\\d+/(\\d+)"))
  for (k in c("Base level", "Exon level", "Intron level", "Intron chain level", "Transcript level", "Locus level")) {
    z <- as.numeric(regmatches(t, regexec(paste0(k, ":\\s+([0-9.]+)\\s+\\|\\s+([0-9.]+)"), t))[[1]][2:3]); v[paste0(gsub(" ", "_", tolower(k)), c("_sn", "_pr"))] <- z }
  v
}
show <- function(files) { res <- sapply(files, parse_stats); colnames(res) <- basename(files); print(res); invisible(res) }
if (mode == "liftoff") {
  stopifnot(length(args) >= 5); od <- args[5]; dir.create(od, showWarnings = FALSE, recursive = TRUE); th <- if (length(args) >= 6) args[6] else "8"
  sh("liftoff", c("-p", th, "-g", shQuote(args[2]), "-o", shQuote(file.path(od, "liftoff_SN3e1_to_SN3v2.gff3")), "-u", shQuote(file.path(od, "unmapped_features.txt")),
                  "-dir", shQuote(file.path(od, "intermediate_files")), shQuote(args[4]), shQuote(args[3])))     # liftoff ... TARGET_GENOME REFERENCE_GENOME
} else if (mode == "compare") {
  stopifnot(length(args) == 4); sh("gffcompare", c("-r", shQuote(args[2]), "-o", shQuote(args[4]), shQuote(args[3]))); show(paste0(args[4], ".stats"))
} else if (mode == "table") show(args[-1]) else stop("mode must be liftoff, compare or table")
