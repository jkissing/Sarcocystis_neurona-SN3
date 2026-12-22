#!/usr/bin/env Rscript
# 08_completeness_table.R -- Supplementary Table 7: BUSCO and compleasm completeness of the SN3_V2 and SN3.e1 protein sets.  Base R only.
#
# Usage:
#   Rscript R/08_completeness_table.R run SN3v2_proteins.faa SN3e1_proteins.faa BUSCO_LINEAGE_DIR COMPLEASM_LIBRARY_DIR OUTDIR [THREADS]
#         BUSCO 5.8.3 (protein mode, odb12 lineages coccidia and apicomplexa, offline) and compleasm 0.2.7 (protein mode) on both protein sets.
#         The FASTA files are first cleaned: ids only in the headers, no stop symbols.  Needs busco and compleasm on the PATH (pixi environment "busco").
#   Rscript R/08_completeness_table.R table OUTDIR
#         reads the results in OUTDIR (busco_<set>_<lineage>/, compleasm_<set>_<lineage>/; set = SN3v2_final or SN3e1) and prints the cells of
#         Supplementary Table 7: counts, percentages and the change of SN3_V2 relative to SN3.e1.
# Values for the final protein set (BUSCO 5.8.3, compleasm 0.2.7; run of 11 Dec 2026), S / D / F / M, coccidia | apicomplexa:
#   SN3_V2  BUSCO 414/2/18/27 | 457/1/13/10;  compleasm 395/21/18/27 | 409/48/14/10.
#   SN3.e1  BUSCO 373/3/30/55 | 412/2/39/28;  compleasm 360/16/30/55 | 373/39/44/25.   (compleasm's own gene-level full_table.tsv gives the same counts.)

args <- commandArgs(TRUE); if (length(args) < 2) stop("usage: see the header of 08_completeness_table.R")
mode <- args[1]; sets <- c("SN3v2_final", "SN3e1"); lins <- c("coccidia", "apicomplexa")
if (mode == "run") {
  stopifnot(length(args) >= 6); od <- args[6]; th <- if (length(args) >= 7) args[7] else "8"; dir.create(file.path(od, "in"), showWarnings = FALSE, recursive = TRUE)
  fa <- c(SN3v2_final = args[2], SN3e1 = args[3])
  for (s in sets) { x <- gsub("\\*", "", readLines(fa[[s]], warn = FALSE)); x <- ifelse(startsWith(x, ">"), sub("\\s.*$", "", x), x); writeLines(x, file.path(od, "in", paste0(s, ".faa"))) }
  for (s in sets) for (l in lins) {
    inp <- file.path(od, "in", paste0(s, ".faa"))
    system2("busco", c("-i", shQuote(inp), "-m", "proteins", "-l", shQuote(file.path(args[4], "lineages", paste0(l, "_odb12"))), "-o", paste0("busco_", s, "_", l), "--out_path", shQuote(od), "-c", th, "--offline", "-f"))
    system2("compleasm", c("protein", "-p", shQuote(inp), "-l", l, "-L", shQuote(args[5]), "-o", shQuote(file.path(od, paste0("compleasm_", s, "_", l))), "-t", th))
  }
} else if (mode == "table") {
  od <- args[2]
  busco <- function(s, l) { t <- paste(readLines(file.path(od, paste0("busco_", s, "_", l), sprintf("short_summary.specific.%s_odb12.busco_%s_%s.txt", l, s, l)), warn = FALSE), collapse = "\n")
    g <- function(lab) as.integer(regmatches(t, regexec(paste0("(\\d+)\\s+", lab), t))[[1]][2])
    c(S = g("Complete and single-copy BUSCOs"), D = g("Complete and duplicated BUSCOs"), F = g("Fragmented BUSCOs"), M = g("Missing BUSCOs"), N = g("Total BUSCO groups searched")) }
  compleasm <- function(s, l) { x <- readLines(file.path(od, paste0("compleasm_", s, "_", l), "summary.txt"), warn = FALSE)
    g <- function(k) as.integer(sub(paste0("^", k, ":[0-9.]+%, (\\d+)"), "\\1", x[grepl(paste0("^", k, ":[0-9.]+%, "), x)]))
    c(S = g("S"), D = g("D"), F = g("F"), M = g("M"), N = as.integer(sub("^N:", "", x[grepl("^N:", x)]))) }
  labs <- c(S = "Complete Single-Copy", D = "Duplicate", F = "Fragmented", M = "Missing")
  for (tool in c("BUSCO", "compleasm")) { fn <- if (tool == "BUSCO") busco else compleasm; dg <- if (tool == "BUSCO") 1 else 2
    cat("\n==", tool, "==\n"); cat(sprintf("%-22s %-20s %-20s %-20s %-20s %-20s %-20s\n", "", "SN3_V2 coccidia", "SN3_V2 apicomplexa", "SN3 coccidia", "SN3 apicomplexa", "change coccidia", "change apicomplexa"))
    R <- lapply(sets, function(s) lapply(lins, function(l) fn(s, l))); names(R) <- sets
    for (k in names(labs)) {
      cell <- function(v) sprintf(paste0("%d (%.", dg, "f%%)"), v[[k]], 100 * v[[k]] / v[["N"]]); chg <- function(n, o) sprintf(paste0("%+d (%+.2f%%)"), n[[k]] - o[[k]], 100 * (n[[k]] - o[[k]]) / o[[k]])
      cat(sprintf("%-22s %-20s %-20s %-20s %-20s %-20s %-20s\n", labs[[k]], cell(R$SN3v2_final[[1]]), cell(R$SN3v2_final[[2]]), cell(R$SN3e1[[1]]), cell(R$SN3e1[[2]]),
                  chg(R$SN3v2_final[[1]], R$SN3e1[[1]]), chg(R$SN3v2_final[[2]], R$SN3e1[[2]])))
    } }
} else stop("mode must be run or table")
