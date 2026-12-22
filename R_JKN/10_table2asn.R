#!/usr/bin/env Rscript
# 10_table2asn.R -- the GenBank submission file (.sqn) from the genome FASTA and the GFF3 with NCBI's table2asn, plus a short summary of its reports.
#
# Usage:  Rscript R/10_table2asn.R TEMPLATE.sbt SN3v2_genome.fsa SN3v2_curated.gff3 OUTDIR [table2asn]
#   TEMPLATE.sbt  the submission template made in NCBI's Submission Portal (authors, affiliations, BioProject, BioSample). It is NOT in this repository (author data).
#                 Its BioProject field must read PRJNA1156086; the script stops if it still holds a submission ID such as SUB14771294.
#   OUTDIR        receives SN3v2_genome.sqn, .val (validator), .dr (discrepancy report), .gbf (GenBank flat file)
#   table2asn     path of the program (default: the one on the PATH); the run of 22 Dec 2026 used build 1.29.324 (Sep 16 2025).
# Flags (the ones of the final run): -M n -J -c w -euk -Z -V vb, gaps of 10 or more N written as scaffold gaps with proximity-ligation evidence (Hi-C),
# organism and strain as source modifiers, and inputs/table2asn_keep_product_names.prt (an EMPTY suspect-product-name rule set: without it table2asn rewrites
# about 500 "conserved protein" names to "hypothetical protein"; we keep them, the manuscript defines the term).
# Expected on the final files: exit status 0, 0 errors, 45 warnings (20 splice donor, 18 splice acceptor, 6 short exon, 1 gene overlap).
# FATAL items of the discrepancy report that we keep on purpose: CONTAINED_CDS (18 opposite-strand pairs), RNA_CDS_OVERLAP (tRNA-Phe SN3V2_s002009995 inside the
# first coding exon of SN3V2_s002009990), and the BACTERIAL_* tests, which are written for bacterial genomes.

args <- commandArgs(TRUE); if (!length(args) %in% 4:5) stop("usage: Rscript 10_table2asn.R TEMPLATE.sbt GENOME.fsa GFF3 OUTDIR [table2asn]")
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
prt <- file.path(here, "..", "inputs", "table2asn_keep_product_names.prt"); stopifnot(file.exists(prt))
t2a <- if (length(args) == 5) args[5] else "table2asn"; if (!nzchar(Sys.which(t2a)) && !file.exists(t2a)) stop("table2asn not found: ", t2a)
tpl <- readLines(args[1], warn = FALSE)
if (any(grepl('"SUB[0-9]+"', tpl))) stop("the template's BioProject field holds a submission ID (SUB...); replace it by PRJNA1156086")
if (!any(grepl('"PRJNA1156086"', tpl, fixed = TRUE))) warning("the template does not mention PRJNA1156086")
od <- args[4]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
a <- c("-t", shQuote(args[1]), "-i", shQuote(args[2]), "-f", shQuote(args[3]), "-outdir", shQuote(od), "-o", shQuote(file.path(od, "SN3v2_genome.sqn")),
       "-M", "n", "-J", "-c", "w", "-euk", "-Z", "-V", "vb", "-gaps-min", "10", "-gap-type", "scaffold", "-l", "proximity-ligation",
       "-j", shQuote("[organism=Sarcocystis neurona] [strain=SN3] [gcode=1]"), "-suspect-rules", shQuote(prt))
st <- system2(t2a, a, stdout = file.path(od, "table2asn_stdout.txt"), stderr = file.path(od, "table2asn_stdout.txt")); cat("table2asn exit status:", st, "\n")
val <- readLines(file.path(od, "SN3v2_genome.val"), warn = FALSE); dr <- readLines(file.path(od, "SN3v2_genome.dr"), warn = FALSE)
sev <- toupper(sub(":.*", "", val)); cat("validator messages:", length(val), "| errors:", sum(sev == "ERROR"), "| warnings:", sum(sev == "WARNING"), "\n")
print(table(sub("^\\S+\\s+\\w+\\s+\\[([^]]+)\\].*", "\\1", val[sev %in% c("ERROR", "WARNING")])))
cat("FATAL discrepancy items:\n"); cat(paste0("  ", unique(substr(dr[startsWith(dr, "FATAL:")], 1, 150))), sep = "\n")
