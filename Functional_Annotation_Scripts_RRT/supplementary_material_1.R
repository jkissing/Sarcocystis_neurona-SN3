rm(list=ls())

if (!require("pacman")) install.packages("pacman")
pacman::p_load(Biostrings, dplyr, tidyr, tibble, openxlsx)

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

genome_fasta <- "sneurona_assembly_renamed.fsa"    
splice_file <- "sneurona_assembly_renamed.splicesites.txt"

 results <- analyze_hisat2_splice_sites(genome_fasta, splice_file)
 write.xlsx(results$donor_sites, "donor_sites.xlsx")
 write.xlsx(results$acceptor_sites, "acceptor_sites.xlsx")
 write.xlsx(results$donor_acceptor_pairs, "donor_acceptor_pairs.xlsx")
