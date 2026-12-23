#!/usr/bin/env Rscript
# Collate the outputs of methods 01-10 (run_methods.sh) into tables (TSV + one Excel workbook)
# and an evidence-matrix figure (PDF / PNG / 600 dpi TIFF).
# Usage: Rscript summarise_methods.R <results/methods dir> <out dir>
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
args <- commandArgs(TRUE)
R   <- if (length(args) >= 1) args[1] else "results/methods"
OUT <- if (length(args) >= 2) args[2] else "methods_summary"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rd <- function(pat) { f <- Sys.glob(file.path(R, pat)); if (!length(f)) return(data.table())
  rbindlist(lapply(f, fread, na.strings = c("", "NA", "-")), fill = TRUE) }
lab <- c(Scal_Giessen16 = "S. calchasi Giessen16", Sneu_SN3v2 = "S. neurona SN3 v2",
         Sneu_SN1 = "S. neurona SN1", Tgon_GCA_049996585 = "T. gondii (control)")
tabs <- list()

## 01 self-alignment: terminal enrichment of self-similarity
s01 <- rd("01_self_alignment/*.ava_summary.tsv")
if (nrow(s01)) tabs$M01_self_alignment <- s01[contig == "__GENOME__",
  .(assembly, genome_bp = length, aligned_terminal_bp, aligned_internal_bp,
    terminal_enrichment = as.numeric(sub(".*=", "", partner_contigs)))]

## 02 TRF arrays in the terminal 500 bp, telomeric period 6-7
s02 <- rd("02_trf/*.trf_ends.tsv")
if (nrow(s02)) {
  s02[, telo := grepl("TTTAGGG|TTAGGGT|TAGGGTT|AGGGTTT|GGGTTTA|GGTTTAG|GTTTAGG|CCCTAAA|CCTAAAC|CTAAACC|TAAACCC|AAACCCT|AACCCTA|ACCCTAA|TTAGGG|TAGGGT|AGGGTT|GGGTTA|GGTTAG|GTTAGG|CCCTAA|CCTAAC|CTAACC|TAACCC|AACCCT|ACCCTA", consensus) & period %in% 6:7]
  tabs$M02_trf_terminal <- s02[in_terminal_500bp == "yes", .(
    arrays_in_terminal_500bp = .N, telomeric_arrays = sum(telo),
    ends_with_telomeric_array = uniqueN(paste(contig, end_side)[telo]),
    max_telomeric_array_bp = if (any(telo)) max((end - start)[telo]) else 0L), by = assembly]
}

## 03 motif panel in terminal 500 bp
s03 <- rd("03_motif500_*.tsv")
if (nrow(s03)) tabs$M03_motif_terminal500 <- s03[, .(
  ends = uniqueN(paste(contig, end_side)),
  ends_ge50pct_covered = uniqueN(paste(contig, end_side)[pct_window_covered >= 50]),
  mean_pct_covered = round(mean(pct_window_covered), 2)), by = .(assembly, motif)]

## 04 k-mer enrichment: top k-mers and whether they are telomeric
s04 <- rd("04_kmer/*.enrichment.tsv")
if (nrow(s04)) {
  tabs$M04_kmer_top <- s04[order(assembly, k, -fold_enrichment * end_count)][, head(.SD, 10), by = .(assembly, k)]
  tabs$M04_kmer_summary <- s04[, .(top200_telomeric = sum(!is.na(telomeric_motif) & telomeric_motif != ""),
                                   top1_unit = repeat_unit[1], top1_enrichment = fold_enrichment[1],
                                   jellyfish_kmc_agree = mean(genome_count_jellyfish == genome_count_kmc)),
                               by = .(assembly, k)]
}

## 05 tidk explore: top motif per assembly
s05 <- rbindlist(lapply(Sys.glob(file.path(R, "05_tidk/*.tidk_explore.tsv")), function(f) {
  d <- fread(f); if (!nrow(d)) return(NULL)
  d[, assembly := sub(".tidk_explore.tsv", "", basename(f))][order(-count)][1:min(5, .N)] }), fill = TRUE)
if (nrow(s05)) tabs$M05_tidk_explore_top5 <- s05

## 06 quarTeT TeloExplorer: per-contig telomere calls
s06 <- rbindlist(lapply(Sys.glob(file.path(R, "06_quartet/*/*.telo.info")), function(f) {
  x <- readLines(f); data.table(assembly = basename(dirname(f)), line = x) }))
if (nrow(s06)) {
  mono <- s06[grepl("^# Telomere repeat monomer", line), .(assembly, monomer = sub(".*: ", "", line))]
  s06 <- s06[!startsWith(line, "#") & grepl("\t", line)]
  s06[, c("contig", "length", "type") := tstrsplit(line, "\t", keep = 1:3)]
  tabs$M06_quartet_telo <- merge(mono, s06[, .(contigs = .N, both = sum(type == "both"), left = sum(type == "left"),
                                   right = sum(type == "right"), none = sum(type == "no")), by = assembly], by = "assembly")
}

## 08 telomerase
s08 <- rd("08_telomerase/TERT_hits.tsv")
if (nrow(s08)) tabs$M08_TERT_miniprot <- s08

## 09 nucmer off-diagonal repeat blocks at contig ends
s09 <- rbindlist(lapply(Sys.glob(file.path(R, "09_nucmer/*.coords")), function(f) {
  d <- fread(f, header = FALSE); if (!nrow(d)) return(NULL)
  setnames(d, 1:13, c("s1", "e1", "s2", "e2", "len1", "len2", "idy", "lenr", "lenq", "covr", "covq", "ref", "qry"))
  d <- d[!(ref == qry & s1 == s2 & e1 == e2)]
  d[, term := pmin(s1, lenr - e1) <= 20000]
  data.table(assembly = sub("\\.self\\..*", "", basename(f)), min_match = sub(".*\\.l(\\d+)\\.coords", "\\1", basename(f)),
             offdiag_alignments = nrow(d), interchromosomal = sum(d$ref != d$qry),
             at_contig_ends_20kb = sum(d$term), pct_at_ends = round(100 * mean(d$term), 1))
}), fill = TRUE)
if (nrow(s09)) tabs$M09_nucmer_repeats <- s09

## 10 RepeatMasker simple / low-complexity
s10 <- rd("10_repeatmasker/*.rm_simple_summary.tsv")
if (nrow(s10)) tabs$M10_repeatmasker <- s10[contig == "__GENOME__", .(assembly, genome_bp = contig_len,
  masked_bp = masked_bp_terminal10kb, pct_masked = pct_terminal10kb, terminal_vs_interior = units_in_terminal1kb)]

## write
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#0F7173", fontColour = "white")
for (n in names(tabs)) {
  fwrite(tabs[[n]], file.path(OUT, paste0(n, ".tsv")), sep = "\t")
  addWorksheet(wb, n); writeData(wb, n, tabs[[n]], headerStyle = hs); freezePane(wb, n, firstRow = TRUE)
  setColWidths(wb, n, seq_along(tabs[[n]]), "auto")
}
saveWorkbook(wb, file.path(OUT, "telomere_methods_tables.xlsx"), overwrite = TRUE)

## evidence matrix: does each method support terminal TTTAGGG telomeres in each assembly?
ev <- list()
if (!is.null(tabs$M02_trf_terminal)) ev$`TRF (terminal 500 bp)` <- tabs$M02_trf_terminal[, .(assembly, v = ends_with_telomeric_array)]
if (!is.null(tabs$M03_motif_terminal500)) ev$`Motif panel ≥50% of 500 bp` <- tabs$M03_motif_terminal500[motif == "TTTAGGG", .(assembly, v = ends_ge50pct_covered)]
if (!is.null(tabs$M04_kmer_summary)) ev$`k-mer (k=21) telomeric in top 200` <- tabs$M04_kmer_summary[k == 21, .(assembly, v = top200_telomeric)]
if (!is.null(tabs$M06_quartet_telo)) ev$`quarTeT TeloExplorer ends` <- tabs$M06_quartet_telo[, .(assembly, v = 2 * both + left + right)]
if (length(ev)) {
  em <- rbindlist(lapply(names(ev), function(n) ev[[n]][, method := n]))
  em[, asm := factor(lab[assembly], levels = lab)]
  p <- ggplot(em, aes(asm, method, fill = pmin(v, 50))) +
    geom_tile(colour = "white", linewidth = 1.2) +
    geom_text(aes(label = v), size = 4, fontface = "bold", colour = ifelse(em$v > 25, "white", "grey15")) +
    scale_fill_gradient(low = "#F4EFE6", high = "#0F7173", name = "Count\n(capped at 50)") +
    labs(x = NULL, y = NULL, title = "Telomere evidence by method") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(face = "italic", angle = 20, hjust = 1), panel.grid = element_blank(),
          plot.title = element_text(face = "bold"))
  for (ext in c("pdf", "png", "tiff")) {
    if (ext == "tiff") ggsave(file.path(OUT, "methods_evidence_matrix.tiff"), p, width = 8, height = 4, dpi = 600, compression = "lzw", bg = "white")
    else ggsave(file.path(OUT, paste0("methods_evidence_matrix.", ext)), p, width = 8, height = 4, dpi = 300, bg = "white")
  }
}
message("wrote ", length(tabs), " tables to ", OUT)
