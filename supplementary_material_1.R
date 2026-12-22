#!/usr/bin/env Rscript
# supplementary_material_1.R -- splice-site usage of the annotated introns: donor, acceptor and donor|acceptor pair counts (Supplementary Table 6).
#
# Author: Jamie K. Norris (original script and analysis).
# Revised 22 Dec 2026 with the assistance of Claude (Anthropic). The counting code below is the original, unchanged; what was changed is only
#   (1) the two input files are now command-line arguments (the old file names remain the defaults),
#   (2) library() instead of pacman, with a message that names a missing package,
#   (3) the %||% operator is defined when R is older than 4.4,
#   (4) the three tables are also written as tab-separated text (TSV), beside the .xlsx files,
#   (5) this header, which says where the splice-site file comes from.
#
# Usage:  Rscript supplementary_material_1.R GENOME.fsa SPLICESITES.txt [OUTDIR]
#   GENOME.fsa       the genome FASTA that the annotation refers to (for the final annotation: SN3v2_genome.fsa)
#   SPLICESITES.txt  four tab-separated columns, no header: chromosome, start, end, strand. This is the output of HISAT2's hisat2_extract_splice_sites.py
#                    (made from a GTF of the annotation), whose coordinates are, as in the comment below, the 0-based position of the last exon base (start)
#                    and the 1-based last intron base (end). To make it for the FINAL annotation, convert SN3v2_curated.gff3 to GTF and run
#                    hisat2_extract_splice_sites.py on it; the introns are the same ones that R/05_splice_sites.R in this repository reads straight from the GFF3.
#   OUTDIR           where the tables are written (default: the current folder)
# Needs: Biostrings, dplyr, tidyr, tibble (and openxlsx for the .xlsx files).
# Output: donor_sites, acceptor_sites, donor_acceptor_pairs as .xlsx and .tsv.
# Expected for the final annotation: 33,255 unique introns; GT|AG 32,799; GC|AG 434 (the 434 quoted in the Results as GC donors).

rm(list=ls())

need <- c("Biostrings", "dplyr", "tidyr", "tibble")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("install these R packages first: ", paste(miss, collapse = ", "), " (Biostrings: BiocManager::install(\"Biostrings\"))")
suppressPackageStartupMessages({ library(Biostrings); library(dplyr); library(tidyr); library(tibble) })
have_xlsx <- requireNamespace("openxlsx", quietly = TRUE)
if (!exists("%||%")) `%||%` <- function(x, y) if (is.null(x)) y else x   # base R has it from version 4.4

#hisat2_extract_splice_sites.py outputs 1-based, and we converted to bed format (0-based)

# Function to extract intron boundaries
extract_boundary_nucleotides <- function(sequence, coord, strand, n) {
  if (coord < 1 || coord + n - 1 > length(sequence)) return(NA_character_)

  subseq <- subseq(sequence, start = coord, end = coord + n - 1)

  if (strand == "-") {
    subseq <- reverseComplement(subseq)
  }

  return(toupper(as.character(subseq)))
}

# Main function to parse HISAT2 splice site output
analyze_hisat2_splice_sites <- function(genome_fasta, splice_file, n_nucs = 2) {
  genome <- readDNAStringSet(genome_fasta)
  names(genome) <- sapply(strsplit(names(genome), " "), `[`, 1)

  splices <- read.table(splice_file, sep = "\t", header = FALSE,
                        col.names = c("chrom", "start", "end", "strand"),
                        stringsAsFactors = FALSE)

  donor_counts <- list()
  acceptor_counts <- list()
  pair_counts <- list()

  for (i in seq_len(nrow(splices))) {
    splice <- splices[i, ]
    chrom <- as.character(splice$chrom)
    strand <- as.character(splice$strand)

    if (!(chrom %in% names(genome))) next
    sequence <- genome[[chrom]]

    donor_site <- NA_character_
    acceptor_site <- NA_character_

    if (strand == "+") {
      donor_site    <- extract_boundary_nucleotides(sequence, splice$start + 2, strand, n_nucs)
      acceptor_site <- extract_boundary_nucleotides(sequence, (splice$end + 1 - n_nucs), strand, n_nucs)
    } else if (strand == "-") {
      donor_site    <- extract_boundary_nucleotides(sequence, (splice$end + 1 - n_nucs), strand, n_nucs)
      acceptor_site <- extract_boundary_nucleotides(sequence, splice$start + 2, strand, n_nucs)
    }

    if (!is.na(donor_site)) donor_counts[[donor_site]] <- (donor_counts[[donor_site]] %||% 0) + 1
    if (!is.na(acceptor_site)) acceptor_counts[[acceptor_site]] <- (acceptor_counts[[acceptor_site]] %||% 0) + 1
    if (!is.na(donor_site) && !is.na(acceptor_site)) {
      pair_key <- paste0(donor_site, "_", acceptor_site)
      pair_counts[[pair_key]] <- (pair_counts[[pair_key]] %||% 0) + 1
    }
  }

  donor_df <- enframe(donor_counts, name = "site", value = "count") %>% mutate(type = "donor")
  acceptor_df <- enframe(acceptor_counts, name = "site", value = "count") %>% mutate(type = "acceptor")
  pair_df <- enframe(pair_counts, name = "donor_acceptor", value = "count") %>%
    separate(donor_acceptor, into = c("donor", "acceptor"), sep = "_") %>%
    arrange(desc(count))

  list(
    donor_sites = donor_df,
    acceptor_sites = acceptor_df,
    donor_acceptor_pairs = pair_df
  )
}

args <- commandArgs(trailingOnly = TRUE)
genome_fasta <- if (length(args) >= 1) args[1] else "sneurona_assembly_renamed.fsa"
splice_file  <- if (length(args) >= 2) args[2] else "sneurona_assembly_renamed.splicesites.txt"
outdir       <- if (length(args) >= 3) args[3] else "."
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

 results <- analyze_hisat2_splice_sites(genome_fasta, splice_file)
 if (have_xlsx) {
   openxlsx::write.xlsx(results$donor_sites, file.path(outdir, "donor_sites.xlsx"))
   openxlsx::write.xlsx(results$acceptor_sites, file.path(outdir, "acceptor_sites.xlsx"))
   openxlsx::write.xlsx(results$donor_acceptor_pairs, file.path(outdir, "donor_acceptor_pairs.xlsx"))
 } else message("openxlsx is not installed: only the TSV files are written")
 flat <- function(d) { d$count <- as.numeric(unlist(d$count)); d }   # the counts are list columns (enframe of a list); plain numbers for the text files
 write.table(flat(results$donor_sites), file.path(outdir, "donor_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
 write.table(flat(results$acceptor_sites), file.path(outdir, "acceptor_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
 write.table(flat(results$donor_acceptor_pairs), file.path(outdir, "donor_acceptor_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
 pr <- flat(results$donor_acceptor_pairs)
 cat("introns read:", sum(pr$count), "| GT|AG:", sum(pr$count[pr$donor == "GT" & pr$acceptor == "AG"]), "| GC|AG:", sum(pr$count[pr$donor == "GC" & pr$acceptor == "AG"]), "\n")
