#!/usr/bin/env Rscript

# Author: Jamie K. Norris (original script and analysis).
# Revised 22 Dec 2026 with the assistance of Claude (Anthropic). The analysis code of sections 2 to 10 is the original and is unchanged. What was changed:
#   (1) the first line read "\#!/usr/bin/env Rscript" (a stray backslash), which R cannot parse; it is now a normal comment line;
#   (2) the four input/output paths of section 1 can be given on the command line (the old ~/Desktop paths remain the defaults), and the tRNAscan-SE file can be given as a fifth argument;
#   (3) this header.
#
# What the script does: it builds the table2asn-ready FASTA and GFF3 of the 2026 August annotation: it removes the contaminant sequence, names every sequence
# (scaffold = at least one run of 10 or more N, otherwise contig; longest first; SN3v2_scaffold_NNN / SN3v2_contig_NNN), gives every gene, RNA, exon and CDS a new identifier and
# the OLD locus tag SN3v2_NNNNN0, takes the product names from the curated workbook, normalizes them for NCBI, writes the gap and gap-overlap reports and runs the submission
# preflight checks. The December 2026 curation (code_for_repository/ and R/01_final_annotation.R) starts from the result of this step; the final locus tags
# SN3V2_<s|c>NNNGGGGGG replace the old ones, which are kept in Supplementary Data File 2.
#
# Usage:  Rscript supplementary_material_3.R [GFF3 FASTA XLSX OUTPUT_DIR [tRNAscan.out]]
#   with no arguments the paths in section 1 below are used.
# Needs: tidyverse, openxlsx, Biostrings.

# ============================================================
# Sarcocystis neurona SN3v2
# Build table2asn-ready FASTA/GFF3 with validation
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(openxlsx)
  library(Biostrings)
})

# ------------------------------------------------------------
# 1. User settings
# ------------------------------------------------------------

locus_prefix <- "SN3v2_"

args <- commandArgs(trailingOnly = TRUE)    # optional: GFF3 FASTA XLSX OUTPUT_DIR [tRNAscan.out]

gff_default <- paste0(
  "~/Desktop/PAPER_Kissinger/",
  "260509_Functional_Annotation_INTERPRO_MERGE/",
  "240510_2020SN3_Annotations_methioninecheck_05.gff3"
)

fasta_default <- paste0(
  "~/Desktop/PAPER_Kissinger/",
  "260509_Functional_Annotation_INTERPRO_MERGE/table2asn/",
  "SN3_nonmt_genome_revised.fasta"
)

xlsx_default <- paste0(
  "~/Desktop/PAPER_Kissinger/",
  "260509_Functional_Annotation_INTERPRO_MERGE/table2asn/",
  "260809_CHECKED/SN3_Function_Structure_InterPro_JKN_3rdPass.xlsx"
)

outdir_default <- paste0(
  "~/Desktop/PAPER_Kissinger/260509_Functional_Annotation_INTERPRO_MERGE/table2asn/260809_CHECKED/260815_error_fix/260816/"
)

gff_path         <- if (length(args) >= 1) args[1] else gff_default
input_fasta_path <- if (length(args) >= 2) args[2] else fasta_default
xlsx_input       <- if (length(args) >= 3) args[3] else xlsx_default
output_dir       <- if (length(args) >= 4) args[4] else outdir_default

output_prefix <- "sneurona_assembly_renamed"
output_fasta_path <- file.path(output_dir, paste0(output_prefix, ".fsa"))
output_gff_path <- file.path(output_dir, paste0(output_prefix, ".gff"))
output_xlsx_path <- file.path(output_dir, "SN3_Updated_Annotations_Renamed.xlsx")
output_gaps_path <- file.path(output_dir, paste0(output_prefix, ".N_gaps.tsv"))
output_gap_overlaps_path <- file.path(
  output_dir,
  paste0(output_prefix, ".annotation_gap_overlaps.tsv")
)

remove_unassigned_trnas <- TRUE

output_internal_stops_path <- file.path(
  output_dir,
  paste0(output_prefix, ".suspect_internal_stop_proteins.tsv")
)

trna_annotation_path <- if (length(args) >= 5) args[5] else file.path(
  output_dir,
  "../sneurona_assembly_renamed.tRNAscan.out"
)

# A sequence is a scaffold when its FASTA sequence contains at least one
# assembly gap of this size. Otherwise it is named as a contig.
gap_min <- 10L

# Exact sequence IDs imported from the other assembly. Remove these from both
# FASTA and GFF3 if present. Exact matching deliberately retains the unrelated
# valid sequence HiC_scaffold_67.
contaminants <- c(
  "scaffold00067",
  "sneu_scaffold00067"
)

# Legacy GFF sequence identifiers that must not be rescued through numeric
# alias matching. These are distinct from the valid FASTA ID HiC_scaffold_67.
excluded_gff_seqids <- c(
  contaminants
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  gff_path,
  input_fasta_path,
  xlsx_input,
  trna_annotation_path
)
missing_files <- required_files[!file.exists(path.expand(required_files))]

if (length(missing_files) > 0L) {
  stop("Missing input file(s):\n", paste(missing_files, collapse = "\n"))
}

cat("Inputs\n")
cat("  FASTA: ", normalizePath(input_fasta_path), "\n", sep = "")
cat("  GFF3:  ", normalizePath(gff_path), "\n", sep = "")
cat("  XLSX:  ", normalizePath(xlsx_input), "\n", sep = "")

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

extract_attr <- function(attributes, key) {
  pattern <- paste0("(?:^|;)", key, "=([^;]+)")
  str_match(replace_na(attributes, ""), pattern)[, 2]
}

has_attr_flag <- function(attributes, key) {
  str_detect(
    replace_na(attributes, ""),
    paste0("(?:^|;)", key, "(?:=true)?(?:;|$)")
  )
}

sanitize_scalar <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, regex("%0A|%0D|%09", ignore_case = TRUE), " ")
  x <- str_replace_all(x, "[\\r\\n\\t]+", " ")
  str_squish(x)
}

is_invalid_product <- function(x) {
  x0 <- replace_na(sanitize_scalar(x), "")
  
  x0 == "" |
    str_to_upper(x0) == "ISSUE" |
    !str_detect(x0, "[[:alpha:]]") |
    str_detect(x0, regex("\\|\\s*transcript=|\\|\\s*gene=", ignore_case = TRUE))
}

choose_product <- function(manual_product, original_product, feature_type) {
  manual_product <- sanitize_scalar(manual_product)
  original_product <- sanitize_scalar(original_product)
  
  chosen <- if_else(
    !is_invalid_product(manual_product),
    manual_product,
    original_product
  )
  
  fallback <- case_when(
    feature_type == "mRNA" ~ "hypothetical protein",
    feature_type == "tRNA" ~ "tRNA-Xxx",
    feature_type == "rRNA" ~ "ribosomal RNA",
    feature_type %in% c("snRNA", "snoRNA") ~ paste0(feature_type, " molecule"),
    feature_type %in% c("ncRNA", "lnc_RNA", "lncRNA") ~ "non-coding RNA",
    TRUE ~ "non-coding RNA"
  )
  
  if_else(is_invalid_product(chosen), fallback, chosen)
}

# Remove only unmatched (), [] or {} characters. Balanced delimiters are
# retained because they can be legitimate components of NCBI product names.
repair_unmatched_delimiters_one <- function(x) {
  x <- sanitize_scalar(x)
  if (is.na(x) || x == "") return(x)
  
  chars <- strsplit(x, "", fixed = TRUE)[[1]]
  keep <- rep(TRUE, length(chars))
  opening <- c("(" = ")", "[" = "]", "{" = "}")
  stack_pos <- integer()
  stack_char <- character()
  
  for (i in seq_along(chars)) {
    ch <- chars[i]
    if (ch %in% names(opening)) {
      stack_pos <- c(stack_pos, i)
      stack_char <- c(stack_char, ch)
    } else if (ch %in% unname(opening)) {
      if (length(stack_char) > 0L &&
          ch == unname(opening[tail(stack_char, 1L)])) {
        stack_pos <- head(stack_pos, -1L)
        stack_char <- head(stack_char, -1L)
      } else {
        keep[i] <- FALSE
      }
    }
  }
  
  if (length(stack_pos) > 0L) keep[stack_pos] <- FALSE
  str_squish(paste0(chars[keep], collapse = ""))
}

repair_unmatched_delimiters <- function(x) {
  vapply(x, repair_unmatched_delimiters_one, character(1), USE.NAMES = FALSE)
}

# High-confidence replacements derived from table2asn discrepancy reports.
# Apply these both before and after the general normalization rules so minor
# differences in capitalization, punctuation, or whitespace cannot allow the
# original suspect wording to reach the submitted GFF3.
is_cog_complex_terminal_product <- function(x) {
  stringr::str_detect(
    replace_na(sanitize_scalar(x), ""),
    stringr::regex(
      # Deliberately tolerate duplicated commas and other punctuation between
      # "component" and "C-terminal" (for example: "component, , c-terminal").
      "\\bcog\\s+complex\\s+component\\b.*\\bc\\s*[- ]?\\s*terminal\\b",
      ignore_case = TRUE
    )
  )
}

is_unknown_function_1769_product <- function(x) {
  stringr::str_detect(
    replace_na(sanitize_scalar(x), ""),
    stringr::regex(
      # Use a contained phrase rather than an exact whole-string match so
      # invisible punctuation or an optional trailing "protein" cannot evade
      # the table2asn correction.
      "\\b(?:protein|domain)\\s+of\\s+unknown\\s+function\\b.*\\b1769\\b",
      ignore_case = TRUE
    )
  )
}

apply_targeted_product_overrides <- function(x) {
  x <- replace_na(sanitize_scalar(x), "")
  
  dplyr::case_when(
    is_cog_complex_terminal_product(x) ~ paste(
      "conserved oligomeric Golgi complex component,",
      "C-terminal domain-containing protein"
    ),
    
    is_unknown_function_1769_product(x) ~ "hypothetical protein",
    
    TRUE ~ x
  )
}

product_repair_reasons_one <- function(x) {
  x <- replace_na(sanitize_scalar(x), "")
  reasons <- character()
  repaired_delimiters <- repair_unmatched_delimiters_one(x)
  
  if (!identical(x, repaired_delimiters)) reasons <- c(reasons, "unmatched delimiter removed")
  if (str_detect(x, "_")) reasons <- c(reasons, "underscore replaced")
  if (str_detect(x, regex("\\b(?:partial|fragment)\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "partial/fragment wording removed")
  }
  if (str_detect(x, regex("\\b(?:homolog(?:ue)?|ortholog)\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "evolutionary wording changed to -like")
  }
  if (str_detect(x, regex("^uncharacterized protein\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "uncharacterized replaced by hypothetical")
  }
  if (str_detect(x, regex("\\bCOG\\s*\\d+\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "COG identifier removed")
  }
  if (str_detect(x, regex("^cog complex component", ignore_case = TRUE))) {
    reasons <- c(reasons, "COG complex abbreviation expanded")
  }
  if (str_detect(x, regex("\\(nuc\\d+\\)", ignore_case = TRUE))) {
    reasons <- c(reasons, "parenthesized NUC alias removed")
  }
  if (str_detect(
    x,
    regex(
      "(?:\\bkiaa\\d+\\b|^yhl\\d+wp|^ge\\d+|^cgd\\d+-\\d+|^vc\\d+|^putative\\s+flj\\d+)",
      ignore_case = TRUE
    )
  )) {
    reasons <- c(reasons, "database, clone, or systematic identifier removed")
  }
  if (str_detect(
    x,
    regex("^(?:protein|domain) of unknown function\\s+\\d+(?:\\s+protein)?$", ignore_case = TRUE)
  )) {
    reasons <- c(reasons, "uninformative numbered product replaced")
  }
  if (str_detect(x, regex("^gp\\d+\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "phage-style gp identifier replaced")
  }
  if (x != "" && !str_detect(x, "[[:alpha:]]")) {
    reasons <- c(reasons, "nonalphabetic product replaced")
  }
  if (str_detect(x, regex("\\sactivity$", ignore_case = TRUE))) {
    reasons <- c(reasons, "trailing activity removed")
  }
  
  if (length(reasons) == 0L) NA_character_ else paste(unique(reasons), collapse = "; ")
}

product_repair_reasons <- function(x) {
  vapply(x, product_repair_reasons_one, character(1), USE.NAMES = FALSE)
}

normalize_ncbi_product <- function(x) {
  x <- sanitize_scalar(x)
  x <- iconv(x, from = "", to = "ASCII//TRANSLIT", sub = "")
  x <- apply_targeted_product_overrides(x)
  x <- repair_unmatched_delimiters(x)
  x <- str_replace_all(x, "_", " ")
  x <- str_replace_all(x, regex("\\bCOG\\s*\\d+\\b", ignore_case = TRUE), "")
  x <- str_replace_all(x, regex("\\b(?:partial|fragment)\\b", ignore_case = TRUE), "")
  x <- str_replace_all(
    x,
    regex("\\s+(?:homolog(?:ue)?|ortholog)(?:\\s+protein)?$", ignore_case = TRUE),
    "-like protein"
  )
  x <- str_replace_all(
    x,
    regex("\\b(?:homolog(?:ue)?|ortholog)\\b", ignore_case = TRUE),
    "like"
  )
  x <- str_replace(x, regex("^uncharacterized protein.*$", ignore_case = TRUE),
                   "hypothetical protein")
  x <- str_replace(x, regex("^gp\\d+.*$", ignore_case = TRUE),
                   "hypothetical protein")
  x <- str_replace(x, regex("\\s+activity$", ignore_case = TRUE), "")
  x <- str_replace_all(x, "\\(\\s*\\)|\\[\\s*\\]|\\{\\s*\\}", "")
  x <- str_replace_all(x, "\\s+-like", "-like")
  # Retain the informative annotation following a generic prefix.
  x <- str_replace(
    x,
    regex("^hypothetical protein\\s*;\\s*", ignore_case = TRUE),
    ""
  )
  
  # Remove prohibited completeness wording.
  x <- str_replace(
    x,
    regex(
      "^upf0468 protein cg5343, complete homology$",
      ignore_case = TRUE
    ),
    "UPF0468 protein CG5343-like protein"
  )
  
  # Known table2asn plural-product corrections.
  x <- str_replace(
    x,
    regex(
      "^nucleotide-diphospho-sugar transferases$",
      ignore_case = TRUE
    ),
    "nucleotide-diphospho-sugar transferase"
  )
  
  x <- str_replace(
    x,
    regex(
      "^alpha/beta knot methyltransferases$",
      ignore_case = TRUE
    ),
    "alpha/beta knot methyltransferase"
  )
  
  # COG here means the conserved oligomeric Golgi complex, not a COG ID.
  x <- str_replace(
    x,
    regex(
      "^cog complex component, c-terminal$",
      ignore_case = TRUE
    ),
    paste(
      "conserved oligomeric Golgi complex component,",
      "C-terminal domain-containing protein"
    )
  )
  
  # Remove aliases that table2asn interprets as database identifiers when an
  # independent descriptive name is already present.
  x <- str_replace_all(
    x,
    regex("\\s*\\(nuc\\d+\\)", ignore_case = TRUE),
    ""
  )
  x <- str_replace(
    x,
    regex("\\s+kiaa\\d+\\s*$", ignore_case = TRUE),
    ""
  )
  
  # A bare numbered "unknown function" label or organism-specific systematic
  # identifier does not provide a defensible product name. Do not apply these
  # rules to established numbered families such as TMEM205, CFAP263, Nopp140,
  # DUF1764, UPF0160, or FAM221A.
  x <- str_replace(
    x,
    regex("^(?:protein|domain) of unknown function\\s+\\d+(?:\\s+protein)?$", ignore_case = TRUE),
    "hypothetical protein"
  )
  x <- str_replace(
    x,
    regex(
      "^(?:yhl\\d+wp(?:-like protein)?(?:, related)?|ge\\d+(?:, related)?|cgd\\d+-\\d+|vc\\d+(?:-like)? domain-containing protein|putative flj\\d+-like protein)$",
      ignore_case = TRUE
    ),
    "hypothetical protein"
  )
  
  # Targeted corrections derived from the table2asn discrepancy report.
  # These replace domain-only, plural, or identifier-derived calls with
  # conventional NCBI product descriptions. Numeric family designations that
  # are biologically meaningful (for example DUF, TMEM, CFAP and Nopp140) are
  # retained for curator review rather than deleted indiscriminately.
  x <- str_replace(
    x,
    regex("^enth/vhs$", ignore_case = TRUE),
    "ENTH/VHS domain-containing protein"
  )
  x <- str_replace(
    x,
    regex("^dna mismatch repair protein muts(?:, n-terminal)?$", ignore_case = TRUE),
    "DNA mismatch repair protein MutS"
  )
  x <- str_replace(
    x,
    regex("^ribosome maturation protein sbds, n-terminal domain superfamily$", ignore_case = TRUE),
    "ribosome maturation protein SBDS"
  )
  x <- str_replace(
    x,
    regex("^ribosomal silencing factor rsfs$", ignore_case = TRUE),
    "ribosomal silencing factor RsfS"
  )
  x <- str_replace(
    x,
    regex("^nucleophile aminohydrolases, n-terminal$", ignore_case = TRUE),
    "nucleophile aminohydrolase, N-terminal domain-containing protein"
  )
  x <- str_replace(
    x,
    regex("^scavenger mrna-decapping enzyme dcps$", ignore_case = TRUE),
    "mRNA-decapping enzyme DcpS"
  )
  x <- str_replace(
    x,
    regex("^gpr180/tmem145 transmembrane domain-containing protein$", ignore_case = TRUE),
    "transmembrane protein, GPR180/TMEM145 family"
  )
  x <- str_replace(
    x,
    regex("^pf04858\\s*\\(?th1\\)?$", ignore_case = TRUE),
    "TH1 family protein"
  )
  
  # Organism-specific clone/systematic identifiers are unsuitable as product
  # names when no independent functional description is available.
  x <- str_replace(
    x,
    regex(
      "^(?:klla0c\\d+p|gh\\d+|cg\\d+|mgc\\d+|(?:putative\\s+)?flj\\d+)(?:[-, ]+(?:like|related|protein))*$",
      ignore_case = TRUE
    ),
    "hypothetical protein"
  )
  
  x <- str_squish(x)
  x <- apply_targeted_product_overrides(x)
  x <- if_else(!str_detect(replace_na(x, ""), "[[:alpha:]]"),
               "hypothetical protein", x)
  if_else(is.na(x) | x == "", "hypothetical protein", x)
}

remaining_product_issues_one <- function(x) {
  x <- replace_na(sanitize_scalar(x), "")
  issues <- character()
  
  if (!identical(x, repair_unmatched_delimiters_one(x))) {
    issues <- c(issues, "unmatched bracket/parenthesis")
  }
  if (str_detect(x, regex("\\b(?:partial|fragment)\\b", ignore_case = TRUE))) {
    issues <- c(issues, "partial/fragment in product")
  }
  if (str_detect(x, regex("\\b(?:homolog(?:ue)?|ortholog)\\b", ignore_case = TRUE))) {
    issues <- c(issues, "evolutionary relationship wording")
  }
  if (str_detect(x, regex("\\bCOG\\s*\\d+\\b", ignore_case = TRUE))) {
    issues <- c(issues, "COG identifier")
  }
  if (str_detect(x, "_")) issues <- c(issues, "underscore")
  if (!str_detect(x, "[[:alpha:]]")) issues <- c(issues, "no letters")
  if (str_detect(x, "\\d{3,}")) issues <- c(issues, "three or more consecutive digits; review identifier")
  if (str_detect(x, regex("\\b(?:proteins|domains|genes)\\b", ignore_case = TRUE))) {
    issues <- c(issues, "possible plural product name")
  }
  
  if (length(issues) == 0L) NA_character_ else paste(unique(issues), collapse = "; ")
}

remaining_product_issues <- function(x) {
  vapply(x, remaining_product_issues_one, character(1), USE.NAMES = FALSE)
}

# Discrepancy-review categories are intentionally broader than fatal product
# errors. They produce one curation row per RNA model, avoiding the duplicate
# mRNA/CDS rows in the table2asn discrepancy report.
product_curation_reasons_one <- function(x) {
  x <- replace_na(sanitize_scalar(x), "")
  reasons <- character()
  
  if (str_detect(
    x,
    regex("\\b(?:klla0c\\d+p|gh\\d+|cg\\d+|mgc\\d+|flj\\d+)\\b", ignore_case = TRUE)
  )) {
    reasons <- c(reasons, "organism-specific or clone identifier")
  }
  if (str_detect(x, "\\d{3,}")) {
    reasons <- c(reasons, "three or more consecutive digits; verify family identifier")
  }
  if (str_detect(x, regex("^gp", ignore_case = TRUE))) {
    reasons <- c(reasons, "starts with gp; verify that this is not a phage identifier")
  }
  if (str_detect(x, regex("\\b(?:proteins|domains|genes)\\b", ignore_case = TRUE))) {
    reasons <- c(reasons, "possible plural product name")
  }
  if (str_detect(x, regex("\\bCOG\\b", ignore_case = FALSE))) {
    reasons <- c(reasons, "COG token; verify biological complex rather than database ID")
  }
  
  if (length(reasons) == 0L) NA_character_ else paste(unique(reasons), collapse = "; ")
}

product_curation_reasons <- function(x) {
  vapply(x, product_curation_reasons_one, character(1), USE.NAMES = FALSE)
}

# Classify table2asn's broad three-consecutive-digit warning without assuming
# that every number is an error. Established protein/family nomenclature is
# retained; obvious identifier-like wording is prioritized for manual review.
numeric_product_review_class_one <- function(x) {
  x <- replace_na(sanitize_scalar(x), "")
  if (!str_detect(x, "\\d{3,}")) return(NA_character_)
  
  if (str_detect(
    x,
    regex(
      "\\b(?:DUF|UPF|FAM|TMEM|NUP|NOPP|CFAP|ABCG|CCDC|CEP|TRS|RTT|VAMP|GPR|ABP)\\s*[-/]?\\d+",
      ignore_case = TRUE
    )
  )) {
    return("likely established numbered protein or family name; verify and retain if supported")
  }
  
  if (str_detect(
    x,
    regex("\\b(?:KIAA|FLJ|CG|GE|CGD|VC|YHL|NUC)\\s*[-_]?\\d+", ignore_case = TRUE)
  )) {
    return("possible database, clone, or systematic identifier; replace unless independently supported")
  }
  
  "numeric biological name; verify against authoritative nomenclature"
}

numeric_product_review_class <- function(x) {
  vapply(x, numeric_product_review_class_one, character(1), USE.NAMES = FALSE)
}

extract_numeric_tokens_one <- function(x) {
  hits <- str_extract_all(replace_na(sanitize_scalar(x), ""), "\\d{3,}")[[1]]
  if (length(hits) == 0L) NA_character_ else paste(unique(hits), collapse = ",")
}

extract_numeric_tokens <- function(x) {
  vapply(x, extract_numeric_tokens_one, character(1), USE.NAMES = FALSE)
}

# Percent-encode characters that have structural meaning in GFF3 column 9.
gff3_encode <- function(x) {
  x <- sanitize_scalar(x)
  x <- str_replace_all(x, "%", "%25")
  x <- str_replace_all(x, ";", "%3B")
  x <- str_replace_all(x, "=", "%3D")
  x <- str_replace_all(x, "&", "%26")
  x <- str_replace_all(x, ",", "%2C")
  x
}

make_attributes <- function(...) {
  fields <- list(...)
  fields <- fields[!vapply(fields, is.null, logical(1))]
  fields <- unlist(fields, use.names = TRUE)
  fields <- fields[!is.na(fields) & fields != ""]
  
  if (length(fields) == 0L) {
    return("")
  }
  
  paste0(names(fields), "=", gff3_encode(fields), collapse = ";")
}

append_attribute <- function(attributes, key, value) {
  attributes <- replace_na(as.character(attributes), "")
  tag <- paste0(key, "=", gff3_encode(value))
  already_present <- str_detect(
    attributes,
    paste0("(?:^|;)", key, "=")
  )
  
  if_else(
    already_present,
    attributes,
    if_else(attributes == "", tag, paste0(attributes, ";", tag))
  )
}

normalize_old_seqid <- function(x) {
  x <- str_trim(as.character(x))
  x <- str_replace(x, "^>", "")
  x <- str_replace(x, "\\s+.*$", "")
  x
}

seqid_number <- function(x) {
  suppressWarnings(as.integer(str_extract(x, "\\d+$")))
}

# ------------------------------------------------------------
# Read coordinate-bearing tRNAscan-SE assignments
# ------------------------------------------------------------

trna_scan_raw <- read.table(
  trna_annotation_path,
  header = FALSE,
  skip = 3L,
  fill = TRUE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (ncol(trna_scan_raw) < 9L) {
  stop(
    "Unexpected tRNAscan-SE output: expected at least 9 columns, found ",
    ncol(trna_scan_raw)
  )
}

trna_scan_raw <- trna_scan_raw[, seq_len(9L), drop = FALSE]

names(trna_scan_raw) <- c(
  "sequence",
  "trna_number",
  "begin",
  "end",
  "isotype",
  "anticodon",
  "intron_begin",
  "intron_end",
  "score"
)

trna_annotation <- trna_scan_raw %>%
  mutate(
    sequence = normalize_old_seqid(sequence),
    trna_number = suppressWarnings(as.integer(trna_number)),
    begin = suppressWarnings(as.integer(begin)),
    end = suppressWarnings(as.integer(end)),
    score = suppressWarnings(as.numeric(score)),
    isotype = sanitize_scalar(isotype),
    anticodon = str_to_upper(sanitize_scalar(anticodon))
  ) %>%
  filter(
    !is.na(sequence),
    sequence != "",
    !is.na(begin),
    !is.na(end)
  ) %>%
  transmute(
    trna_seqid = sequence,
    trna_start = pmin(begin, end),
    trna_end = pmax(begin, end),
    trna_strand = if_else(begin <= end, "+", "-"),
    trna_number,
    trna_isotype = isotype,
    trna_anticodon = anticodon,
    trna_score = score,
    # NCBI uses tRNA-Met for the eukaryotic initiator methionine tRNA.
    trna_product = case_when(
      trna_isotype == "iMet" ~ "tRNA-Met",
      trna_isotype %in% c(
        "", "Undet", "Undetermined", "Sup", "Pseudo"
      ) ~ NA_character_,
      TRUE ~ paste0("tRNA-", trna_isotype)
    )
  )

duplicate_trna_coordinates <- trna_annotation %>%
  count(
    trna_seqid,
    trna_start,
    trna_end,
    trna_strand,
    name = "assignments"
  ) %>%
  filter(assignments > 1L)

if (nrow(duplicate_trna_coordinates) > 0L) {
  stop(
    nrow(duplicate_trna_coordinates),
    " genomic tRNA locations have multiple tRNAscan-SE assignments."
  )
}

cat("\ntRNAscan-SE\n")
cat("  Parsed calls: ", nrow(trna_annotation), "\n", sep = "")

# ------------------------------------------------------------
# 3. Read FASTA, remove contaminants, and create the name map
# ------------------------------------------------------------

fa <- readDNAStringSet(input_fasta_path)
old_fasta_ids <- normalize_old_seqid(names(fa))

if (anyDuplicated(old_fasta_ids)) {
  stop("Input FASTA contains duplicate sequence identifiers.")
}

# Remove only identifiers explicitly named above. Numeric-suffix matching is
# unsafe because unrelated naming systems can reuse the same terminal number.
is_contaminant <- old_fasta_ids %in% contaminants

removed_sequences <- tibble(
  old_seqid = old_fasta_ids[is_contaminant],
  length = width(fa)[is_contaminant]
)

fa <- fa[!is_contaminant]
old_fasta_ids <- old_fasta_ids[!is_contaminant]

# Detect actual N-runs in each retained sequence.
has_gap <- vcountPattern(
  pattern = DNAString(paste(rep("N", gap_min), collapse = "")),
  subject = fa,
  fixed = TRUE
) > 0L

name_map <- tibble(
  old_name = old_fasta_ids,
  old_number = seqid_number(old_fasta_ids),
  sequence_length = width(fa),
  sequence_class = if_else(has_gap, "scaffold", "contig")
) %>%
  mutate(
    class_order = if_else(sequence_class == "scaffold", 1L, 2L)
  ) %>%
  arrange(class_order, desc(sequence_length), old_name) %>%
  group_by(sequence_class) %>%
  mutate(class_index = row_number()) %>%
  ungroup() %>%
  mutate(
    new_short_name = paste0(sequence_class, "_", sprintf("%03d", class_index)),
    new_name = paste0(locus_prefix, new_short_name)
  ) %>%
  select(-class_order)

if (anyDuplicated(name_map$new_name)) {
  stop("Internal error: duplicate renamed FASTA identifiers.")
}

# Support the identifier variants present in earlier annotation files.
lookup_keys <- bind_rows(
  name_map %>% transmute(key = old_name, value = new_name),
  name_map %>% transmute(key = str_replace(old_name, "^HiC_", ""), value = new_name),
  name_map %>% transmute(key = paste0("HiC_scaffold_", old_number), value = new_name),
  name_map %>% transmute(key = paste0("HiC_scaffold", sprintf("%05d", old_number)), value = new_name),
  name_map %>% transmute(key = paste0("scaffold_", old_number), value = new_name),
  name_map %>% transmute(key = paste0("scaffold", sprintf("%05d", old_number)), value = new_name),
  name_map %>% transmute(key = paste0("sneu_scaffold", sprintf("%05d", old_number)), value = new_name)
) %>%
  filter(!is.na(key), key != "") %>%
  distinct(key, .keep_all = TRUE)

seqid_lookup <- setNames(lookup_keys$value, lookup_keys$key)
number_lookup <- setNames(name_map$new_name, as.character(name_map$old_number))

# Reorder the FASTA using the same descending-length order used for numbering.
fa <- fa[match(name_map$old_name, old_fasta_ids)]
names(fa) <- name_map$new_name
writeXStringSet(fa, filepath = output_fasta_path, format = "fasta")

# Enumerate every N-run in the renamed, length-sorted FASTA. These coordinates
# are 1-based and inclusive, matching GFF3 coordinates.
extract_n_runs <- function(sequence, seqid) {
  hits <- gregexpr("N+", as.character(sequence), perl = TRUE)[[1]]
  
  if (length(hits) == 1L && hits[1] == -1L) {
    return(tibble(
      seqid = character(),
      gap_start = integer(),
      gap_end = integer(),
      gap_length = integer(),
      is_assembly_gap = logical()
    ))
  }
  
  hit_lengths <- attr(hits, "match.length")
  
  tibble(
    seqid = seqid,
    gap_start = as.integer(hits),
    gap_end = as.integer(hits + hit_lengths - 1L),
    gap_length = as.integer(hit_lengths),
    is_assembly_gap = gap_length >= gap_min
  )
}

n_gaps <- map2_dfr(
  as.list(fa),
  names(fa),
  extract_n_runs
) %>%
  arrange(match(seqid, name_map$new_name), gap_start)

write.table(
  n_gaps,
  file = output_gaps_path,
  sep = "\t",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE
)

cat("\nFASTA\n")
cat("  Retained sequences: ", length(fa), "\n", sep = "")
cat("  Removed FASTA sequences: ", nrow(removed_sequences), "\n", sep = "")
cat("  Scaffolds: ", sum(name_map$sequence_class == "scaffold"), "\n", sep = "")
cat("  Contigs: ", sum(name_map$sequence_class == "contig"), "\n", sep = "")
cat("  N-runs detected: ", nrow(n_gaps), "\n", sep = "")
cat("  Assembly gaps (>= ", gap_min, " Ns): ",
    sum(n_gaps$is_assembly_gap), "\n", sep = "")

# ------------------------------------------------------------
# 4. Read the annotation workbook and build a product lookup
# ------------------------------------------------------------

annotation_xlsx <- read.xlsx(xlsx_input, colNames = TRUE)

required_xlsx_columns <- c("Query_Sequence", "Final_Call_manual")
missing_xlsx_columns <- setdiff(required_xlsx_columns, names(annotation_xlsx))

if (length(missing_xlsx_columns) > 0L) {
  stop(
    "XLSX is missing required column(s): ",
    paste(missing_xlsx_columns, collapse = ", ")
  )
}

product_lookup_long <- annotation_xlsx %>%
  transmute(
    excel_row = row_number() + 1L,
    query = sanitize_scalar(Query_Sequence),
    clean_query = str_replace(query, "(-mRNA-\\d+)?(-\\d+)?$", ""),
    manual_product_raw = as.character(Final_Call_manual),
    manual_product = sanitize_scalar(Final_Call_manual),
    manual_product_invalid = is_invalid_product(Final_Call_manual)
  ) %>%
  filter(!is.na(query), query != "")

ambiguous_clean_queries <- product_lookup_long %>%
  filter(!manual_product_invalid) %>%
  distinct(clean_query, manual_product) %>%
  count(clean_query, name = "n_products") %>%
  filter(n_products > 1L)

if (nrow(ambiguous_clean_queries) > 0L) {
  warning(
    nrow(ambiguous_clean_queries),
    " cleaned query identifiers map to multiple products; fallback matching ",
    "is disabled for those identifiers."
  )
}

exact_product_lookup <- product_lookup_long %>%
  filter(!manual_product_invalid) %>%
  distinct(query, .keep_all = TRUE) %>%
  select(query, exact_product = manual_product)

fallback_product_lookup <- product_lookup_long %>%
  filter(
    !manual_product_invalid,
    !clean_query %in% ambiguous_clean_queries$clean_query
  ) %>%
  distinct(clean_query, .keep_all = TRUE) %>%
  select(clean_query, fallback_product = manual_product)

# ------------------------------------------------------------
# 5. Read GFF3 and map its sequence identifiers
# ------------------------------------------------------------

gff_lines <- readLines(gff_path, warn = FALSE)
fasta_directive <- which(gff_lines == "##FASTA")

if (length(fasta_directive) > 0L) {
  gff_lines <- gff_lines[seq_len(fasta_directive[1] - 1L)]
}

body_lines <- gff_lines[
  !str_starts(gff_lines, "#") & nzchar(str_trim(gff_lines))
]

field_counts <- str_count(body_lines, fixed("\t")) + 1L
if (any(field_counts != 9L)) {
  bad <- which(field_counts != 9L)
  stop(
    "Input GFF3 contains ", length(bad),
    " non-comment row(s) without exactly 9 tab-delimited fields. ",
    "First offending body row: ", bad[1]
  )
}

gff <- read.delim(
  text = body_lines,
  sep = "\t",
  header = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE,
  col.names = c(
    "seqid", "source", "type", "start", "end",
    "score", "strand", "phase", "attributes"
  )
) %>%
  mutate(
    input_row = row_number(),
    old_seqid = normalize_old_seqid(seqid),
    old_number = seqid_number(old_seqid),
    raw_id = extract_attr(attributes, "ID"),
    raw_parent = extract_attr(attributes, "Parent"),
    original_product = extract_attr(attributes, "product"),
    original_name = extract_attr(attributes, "Name"),
    original_ncrna_class = extract_attr(attributes, "ncRNA_class"),
    is_pseudo = has_attr_flag(attributes, "pseudo"),
    pseudogene_type = extract_attr(attributes, "pseudogene"),
    is_partial = has_attr_flag(attributes, "partial")
  )

gff <- gff %>%
  mutate(
    explicitly_excluded = old_seqid %in% excluded_gff_seqids,
    seqid = if_else(
      explicitly_excluded,
      NA_character_,
      unname(seqid_lookup[old_seqid])
    ),
    seqid = coalesce(
      seqid,
      if_else(
        explicitly_excluded,
        NA_character_,
        unname(seqid_lookup[str_replace(old_seqid, "^HiC_", "")])
      ),
      if_else(
        explicitly_excluded,
        NA_character_,
        unname(number_lookup[as.character(old_number)])
      )
    )
  )

# Annotation rows cannot be retained when their underlying sequence is absent
# from the input FASTA or when their exact legacy seqid is explicitly excluded.
# Report and remove those rows without removing any valid FASTA records.
unmapped_gff_seqids <- gff %>%
  filter(is.na(seqid)) %>%
  distinct(old_seqid, explicitly_excluded)

removed_gff_features <- gff %>%
  filter(is.na(seqid)) %>%
  count(old_seqid, type, name = "features_removed") %>%
  arrange(old_seqid, type)

cat("  Removed GFF features on absent/excluded sequences: ",
    sum(removed_gff_features$features_removed), "\n", sep = "")

if (nrow(unmapped_gff_seqids) > 0L) {
  cat("  Absent/excluded GFF sequence IDs: ",
      paste(unmapped_gff_seqids$old_seqid, collapse = ", "), "\n", sep = "")
}

gff <- gff %>%
  filter(!is.na(seqid)) %>%
  select(-explicitly_excluded)

if (any(is.na(gff$raw_id[gff$type %in% c("gene", "mRNA", "tRNA", "rRNA", "ncRNA")])) ) {
  stop("One or more gene/RNA features lack a GFF3 ID attribute.")
}

# ------------------------------------------------------------
# 6. Assign new gene and transcript identifiers
# ------------------------------------------------------------

transcript_types <- c(
  "mRNA", "tRNA", "rRNA", "ncRNA", "snRNA", "snoRNA",
  "lnc_RNA", "lncRNA", "transcript", "pseudogenic_transcript"
)

genes <- gff %>%
  filter(type == "gene") %>%
  arrange(match(seqid, name_map$new_name), start, end, input_row) %>%
  mutate(
    gene_index = row_number(),
    new_gene_id = paste0("gene_", gene_index),
    locus_tag = paste0(locus_prefix, sprintf("%05d0", gene_index))
  )

if (anyDuplicated(genes$raw_id)) {
  stop("Input GFF3 contains duplicate gene ID attributes.")
}

gene_id_lookup <- setNames(genes$new_gene_id, genes$raw_id)
gene_locus_lookup <- setNames(genes$locus_tag, genes$new_gene_id)

transcripts <- gff %>%
  filter(type %in% transcript_types) %>%
  arrange(match(seqid, name_map$new_name), start, end, input_row) %>%
  mutate(
    transcript_index = row_number(),
    new_rna_id = paste0("rna_", transcript_index),
    new_gene_parent = unname(gene_id_lookup[raw_parent]),
    clean_query = str_replace(raw_id, "(-mRNA-\\d+)?(-\\d+)?$", "")
  ) %>%
  left_join(exact_product_lookup, by = c("raw_id" = "query")) %>%
  left_join(
    trna_annotation,
    by = c(
      "seqid" = "trna_seqid",
      "start" = "trna_start",
      "end" = "trna_end",
      "strand" = "trna_strand"
    )
  ) %>%
  left_join(fallback_product_lookup, by = "clean_query") %>%
  mutate(
    manual_product = coalesce(
      exact_product,
      fallback_product
    ),
    
    selected_product = case_when(
      type == "tRNA" & !is.na(trna_product) ~ trna_product,
      TRUE ~ choose_product(
        manual_product,
        original_product,
        type
      )
    ),
    
    product_repair_reason = product_repair_reasons(
      selected_product
    ),
    
    product = normalize_ncbi_product(
      selected_product
    ),
    
    product_was_repaired =
      product != selected_product,
    
    product_source = case_when(
      type == "tRNA" & !is.na(trna_product) ~ "tRNAscan-SE",
      !is_invalid_product(exact_product) ~ "Excel exact",
      !is_invalid_product(fallback_product) ~ "Excel fallback",
      !is_invalid_product(original_product) ~ "original GFF3",
      TRUE ~ "automatic fallback"
    )
  )

# ------------------------------------------------------------
# Standardize products for the nuclear rRNA transcription unit
# ------------------------------------------------------------

rrna_product_map <- transcripts %>%
  filter(type == "rRNA") %>%
  group_by(seqid, strand) %>%
  arrange(
    if_else(strand == "+", start, -start),
    .by_group = TRUE
  ) %>%
  mutate(
    rrna_order = row_number(),
    standard_rrna_product = case_when(
      n() == 3L & rrna_order == 1L ~ "18S ribosomal RNA",
      n() == 3L & rrna_order == 2L ~ "5.8S ribosomal RNA",
      n() == 3L & rrna_order == 3L ~ "28S ribosomal RNA",
      end - start + 1L <= 250L      ~ "5.8S ribosomal RNA",
      TRUE                          ~ NA_character_
    )
  ) %>%
  ungroup() %>%
  select(new_rna_id, standard_rrna_product)

transcripts <- transcripts %>%
  left_join(
    rrna_product_map,
    by = "new_rna_id"
  ) %>%
  mutate(
    selected_product = if_else(
      type == "rRNA" & !is.na(standard_rrna_product),
      standard_rrna_product,
      selected_product
    ),
    product = if_else(
      type == "rRNA" & !is.na(standard_rrna_product),
      standard_rrna_product,
      product
    ),
    product_source = if_else(
      type == "rRNA" & !is.na(standard_rrna_product),
      "standardized rRNA transcription-unit order",
      product_source
    ),
    product_was_repaired = if_else(
      type == "rRNA" & !is.na(standard_rrna_product),
      TRUE,
      product_was_repaired
    )
  )

# Reapply the targeted rules after all type-specific product edits. This is the
# last product-column mutation before GFF3 attributes are constructed.
transcripts <- transcripts %>%
  mutate(
    product = apply_targeted_product_overrides(product),
    product_was_repaired = product_was_repaired | product != selected_product
  )

# Defensive assertion: these high-confidence replacements must be reflected in
# the final product column before attributes are constructed. Test directly for
# the prohibited source wording rather than comparing against the same helper,
# so a future regression in the helper cannot make this check silently pass.
targeted_product_override_failures <- transcripts %>%
  filter(
    is_cog_complex_terminal_product(product) |
      is_unknown_function_1769_product(product)
  ) %>%
  select(
    raw_id, new_rna_id, new_gene_parent, type, seqid, start, end,
    selected_product, product
  )

if (nrow(targeted_product_override_failures) > 0L) {
  stop(
    nrow(targeted_product_override_failures),
    " targeted product-name overrides were not applied."
  )
}

trna_annotation_audit <- transcripts %>%
  filter(type == "tRNA") %>%
  transmute(
    rna_id = new_rna_id,
    gene_id = new_gene_parent,
    raw_rna_id = raw_id,
    seqid,
    start,
    end,
    strand,
    trna_number,
    trna_isotype,
    assigned_product = product,
    anticodon = trna_anticodon,
    trna_score,
    product_source,
    mapping_status = if_else(
      is.na(trna_product),
      "no exact coordinate-matched tRNAscan-SE assignment",
      "assigned"
    )
  )

used_trna_coordinates <- transcripts %>%
  filter(type == "tRNA", !is.na(trna_product)) %>%
  transmute(
    trna_seqid = seqid,
    trna_start = start,
    trna_end = end,
    trna_strand = strand
  ) %>%
  distinct()

unused_trnascan_calls <- trna_annotation %>%
  anti_join(
    used_trna_coordinates,
    by = c(
      "trna_seqid",
      "trna_start",
      "trna_end",
      "trna_strand"
    )
  )

unresolved_trna_annotations <- transcripts %>%
  filter(type == "tRNA", is.na(trna_product)) %>%
  select(
    new_rna_id,
    new_gene_parent,
    raw_id,
    seqid,
    start,
    end,
    strand,
    original_product
  )

cat("\ntRNA ANNOTATION\n")
cat(
  "  tRNAs in retained GFF3: ",
  nrow(trna_annotation_audit),
  "\n",
  sep = ""
)
cat(
  "  Amino-acid assignments applied: ",
  sum(trna_annotation_audit$mapping_status == "assigned"),
  "\n",
  sep = ""
)
cat(
  "  Unresolved tRNAs: ",
  nrow(unresolved_trna_annotations),
  "\n",
  sep = ""
)
cat(
  "  Unused tRNAscan-SE calls: ",
  nrow(unused_trnascan_calls),
  "\n",
  sep = ""
)

missing_transcript_gene_parents <- transcripts %>%
  filter(is.na(new_gene_parent))

if (nrow(missing_transcript_gene_parents) > 0L) {
  stop(
    nrow(missing_transcript_gene_parents),
    " RNA features do not resolve to a gene Parent."
  )
}

if (anyDuplicated(transcripts$raw_id)) {
  stop("Input GFF3 contains duplicate transcript/RNA ID attributes.")
}

rna_id_lookup <- setNames(transcripts$new_rna_id, transcripts$raw_id)
rna_gene_lookup <- setNames(transcripts$new_gene_parent, transcripts$new_rna_id)
rna_product_lookup <- setNames(transcripts$product, transcripts$new_rna_id)

# ------------------------------------------------------------
# 7. Rebuild gene, RNA, exon, and CDS rows
# ------------------------------------------------------------

gene_rows <- genes %>%
  rowwise() %>%
  mutate(
    new_attributes = make_attributes(
      ID = new_gene_id,
      locus_tag = locus_tag,
      pseudogene = if (!is.na(pseudogene_type)) pseudogene_type else NULL,
      pseudo = if (is_pseudo && is.na(pseudogene_type)) "true" else NULL,
      partial = if (is_partial) "true" else NULL
    ),
    parent_gene_id = new_gene_id
  ) %>%
  ungroup()

rna_rows <- transcripts %>%
  rowwise() %>%
  mutate(
    new_attributes = make_attributes(
      ID = new_rna_id,
      Parent = new_gene_parent,
      product = product,
      
      anticodon = if (
        type == "tRNA" &&
        !is.na(trna_anticodon)
      ) {
        trna_anticodon
      } else {
        NULL
      },
      
      ncRNA_class = if (
        !is.na(original_ncrna_class)
      ) {
        original_ncrna_class
      } else {
        NULL
      },
      
      pseudogene = if (
        !is.na(pseudogene_type)
      ) {
        pseudogene_type
      } else {
        NULL
      },
      
      pseudo = if (
        is_pseudo &&
        is.na(pseudogene_type)
      ) {
        "true"
      } else {
        NULL
      },
      
      partial = if (is_partial) {
        "true"
      } else {
        NULL
      }
    ),
    parent_gene_id = new_gene_parent
  ) %>%
  ungroup()

# Expand comma-separated Parent attributes so shared subfeatures are explicit.
subfeatures <- gff %>%
  filter(type %in% c("exon", "CDS")) %>%
  filter(!is.na(raw_parent), raw_parent != "") %>%
  separate_longer_delim(raw_parent, delim = ",") %>%
  mutate(
    raw_parent = str_trim(raw_parent),
    new_rna_parent = unname(rna_id_lookup[raw_parent]),
    parent_gene_id = unname(rna_gene_lookup[new_rna_parent]),
    product = unname(rna_product_lookup[new_rna_parent])
  )

unresolved_subfeatures <- subfeatures %>%
  filter(is.na(new_rna_parent))

if (nrow(unresolved_subfeatures) > 0L) {
  stop(
    nrow(unresolved_subfeatures),
    " exon/CDS rows do not resolve to an RNA Parent."
  )
}

subfeatures <- subfeatures %>%
  group_by(type) %>%
  mutate(feature_index = row_number()) %>%
  ungroup() %>%
  mutate(
    new_feature_id = if_else(
      type == "CDS",
      paste0("cds_", new_rna_parent),
      paste0("exon_", feature_index)
    )
  ) %>%
  rowwise() %>%
  mutate(
    new_attributes = make_attributes(
      ID = new_feature_id,
      Parent = new_rna_parent,
      product = if (type == "CDS") product else NULL,
      partial = if (is_partial) "true" else NULL
    )
  ) %>%
  ungroup()

# Keep original CDS phases. Non-CDS phase must be '.'.
invalid_original_phases <- gff %>%
  filter(type == "CDS", !phase %in% c("0", "1", "2"))

if (nrow(invalid_original_phases) > 0L) {
  stop(
    nrow(invalid_original_phases),
    " CDS rows have missing/invalid original phases. The script will not ",
    "guess their reading frame."
  )
}

subfeatures <- subfeatures %>%
  mutate(
    phase = if_else(type == "CDS", as.character(phase), ".")
  )

# Every CDS segment must be contained within exactly one exon belonging to the
# same RNA. Expand an overlapping exon by the minimum amount needed to contain
# its CDS; never move the CDS or alter its phase.
exon_cds_matches <- suppressWarnings(inner_join(
  subfeatures %>%
    filter(type == "exon") %>%
    transmute(
      new_rna_parent, seqid, strand,
      exon_input_row = input_row,
      exon_id = new_feature_id,
      exon_start = start,
      exon_end = end
    ),
  subfeatures %>%
    filter(type == "CDS") %>%
    transmute(
      new_rna_parent, seqid, strand,
      cds_input_row = input_row,
      cds_id = new_feature_id,
      cds_start = start,
      cds_end = end
    ),
  by = c("new_rna_parent", "seqid", "strand")
)) %>%
  filter(exon_start <= cds_end, exon_end >= cds_start)

cds_exon_match_counts <- exon_cds_matches %>%
  distinct(new_rna_parent, cds_input_row, exon_input_row) %>%
  count(new_rna_parent, cds_input_row, name = "matching_exons")

all_cds_keys <- subfeatures %>%
  filter(type == "CDS") %>%
  distinct(new_rna_parent, cds_input_row = input_row)

ambiguous_cds_exon_matches <- all_cds_keys %>%
  left_join(cds_exon_match_counts, by = c("new_rna_parent", "cds_input_row")) %>%
  mutate(matching_exons = replace_na(matching_exons, 0L)) %>%
  filter(matching_exons != 1L)

if (nrow(ambiguous_cds_exon_matches) > 0L) {
  stop(
    nrow(ambiguous_cds_exon_matches),
    " CDS segments do not overlap exactly one exon from the same RNA; ",
    "automatic exon adjustment is ambiguous."
  )
}

exon_required_bounds <- exon_cds_matches %>%
  group_by(new_rna_parent, exon_input_row) %>%
  summarise(
    required_start = min(c(exon_start, cds_start)),
    required_end = max(c(exon_end, cds_end)),
    .groups = "drop"
  )

exon_cds_adjustments <- subfeatures %>%
  filter(type == "exon") %>%
  left_join(
    exon_required_bounds,
    by = c("new_rna_parent", "input_row" = "exon_input_row")
  ) %>%
  transmute(
    new_rna_parent, exon_id = new_feature_id, seqid, strand,
    old_start = start, old_end = end,
    new_start = coalesce(required_start, start),
    new_end = coalesce(required_end, end)
  ) %>%
  filter(old_start != new_start | old_end != new_end)

subfeatures <- subfeatures %>%
  left_join(
    exon_required_bounds,
    by = c("new_rna_parent", "input_row" = "exon_input_row")
  ) %>%
  mutate(
    start = if_else(type == "exon", coalesce(required_start, start), start),
    end = if_else(type == "exon", coalesce(required_end, end), end)
  ) %>%
  select(-required_start, -required_end)

# Reconcile parent bounds without masking identity or strand errors. GFF3 parent
# spans occasionally omit a terminal child base or UTR/exon extent. Extending a
# parent to cover its same-sequence, same-strand children is safe; changing a
# strand or sequence assignment is not.
rna_identity <- rna_rows %>%
  select(new_rna_id, rna_seqid = seqid, rna_strand = strand)

subfeature_identity_conflicts <- subfeatures %>%
  left_join(rna_identity, by = c("new_rna_parent" = "new_rna_id")) %>%
  filter(seqid != rna_seqid | strand != rna_strand)

rna_child_bounds <- subfeatures %>%
  group_by(new_rna_parent) %>%
  summarise(
    child_min_start = min(start),
    child_max_end = max(end),
    .groups = "drop"
  )

rna_bound_adjustments <- rna_rows %>%
  left_join(rna_child_bounds, by = c("new_rna_id" = "new_rna_parent")) %>%
  transmute(
    new_rna_id,
    raw_id,
    seqid,
    old_start = start,
    old_end = end,
    new_start = if_else(!is.na(child_min_start), pmin(start, child_min_start), start),
    new_end = if_else(!is.na(child_max_end), pmax(end, child_max_end), end)
  ) %>%
  filter(old_start != new_start | old_end != new_end)

rna_rows <- rna_rows %>%
  left_join(rna_child_bounds, by = c("new_rna_id" = "new_rna_parent")) %>%
  mutate(
    start = if_else(!is.na(child_min_start), pmin(start, child_min_start), start),
    end = if_else(!is.na(child_max_end), pmax(end, child_max_end), end)
  ) %>%
  select(-child_min_start, -child_max_end)

gene_identity <- gene_rows %>%
  select(new_gene_id, gene_seqid = seqid, gene_strand = strand)

rna_identity_conflicts <- rna_rows %>%
  left_join(gene_identity, by = c("new_gene_parent" = "new_gene_id")) %>%
  filter(seqid != gene_seqid | strand != gene_strand)

gene_rna_bounds <- rna_rows %>%
  group_by(new_gene_parent) %>%
  summarise(
    rna_min_start = min(start),
    rna_max_end = max(end),
    .groups = "drop"
  )

gene_bound_adjustments <- gene_rows %>%
  left_join(gene_rna_bounds, by = c("new_gene_id" = "new_gene_parent")) %>%
  transmute(
    new_gene_id,
    raw_id,
    seqid,
    old_start = start,
    old_end = end,
    new_start = if_else(!is.na(rna_min_start), rna_min_start, start),
    new_end = if_else(!is.na(rna_max_end), rna_max_end, end)
  ) %>%
  filter(old_start != new_start | old_end != new_end)

gene_rows <- gene_rows %>%
  left_join(gene_rna_bounds, by = c("new_gene_id" = "new_gene_parent")) %>%
  mutate(
    start = if_else(!is.na(rna_min_start), rna_min_start, start),
    end = if_else(!is.na(rna_max_end), rna_max_end, end)
  ) %>%
  select(-rna_min_start, -rna_max_end)

# ------------------------------------------------------------
# 8. Assemble and sort the final GFF3
# ------------------------------------------------------------

final_gff <- bind_rows(
  gene_rows,
  rna_rows,
  subfeatures
) %>%
  mutate(
    feature_rank = case_when(
      type == "gene" ~ 1L,
      type %in% transcript_types ~ 2L,
      type == "exon" ~ 3L,
      type == "CDS" ~ 4L,
      TRUE ~ 5L
    ),
    sequence_rank = match(seqid, name_map$new_name),
    parent_gene_start = unname(
      setNames(gene_rows$start, gene_rows$new_gene_id)[parent_gene_id]
    ),
    attributes = new_attributes
  ) %>%
  arrange(sequence_rank, parent_gene_start, parent_gene_id,
          feature_rank, start, end, input_row) %>%
  select(
    seqid, source, type, start, end, score,
    strand, phase, attributes, parent_gene_id
  ) %>%
  mutate(feature_row = row_number())

# ------------------------------------------------------------
# Remove tRNA models unsupported by tRNAscan-SE
# ------------------------------------------------------------

unassigned_trna_gene_ids <- unresolved_trna_annotations %>%
  distinct(new_gene_parent) %>%
  pull(new_gene_parent) %>%
  na.omit() %>%
  as.character()

removed_unassigned_trna_features <- final_gff %>%
  filter(parent_gene_id %in% unassigned_trna_gene_ids) %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    parent_id = extract_attr(attributes, "Parent"),
    removal_reason =
      "tRNA lacked an unambiguous tRNAscan-SE amino-acid assignment"
  )

if (remove_unassigned_trnas) {
  # Remove the complete gene hierarchy.
  final_gff <- final_gff %>%
    filter(!parent_gene_id %in% unassigned_trna_gene_ids)
  
  gene_rows <- gene_rows %>%
    filter(!new_gene_id %in% unassigned_trna_gene_ids)
  
  rna_rows <- rna_rows %>%
    filter(!new_gene_parent %in% unassigned_trna_gene_ids)
  
  subfeatures <- subfeatures %>%
    filter(!parent_gene_id %in% unassigned_trna_gene_ids)
  
  # Prevent removed models from triggering the later fatal check.
  unresolved_trna_annotations <- unresolved_trna_annotations %>%
    filter(!new_gene_parent %in% unassigned_trna_gene_ids)
}

cat("\nREMOVED UNSUPPORTED tRNAs\n")
cat(
  "  Gene models removed: ",
  length(unassigned_trna_gene_ids),
  "\n",
  sep = ""
)

# Intersect features with N-runs and classify how each interval meets a gap.
classify_gap_overlaps <- function(features) {
  suppressWarnings(inner_join(
    features %>% mutate(
      feature_id = extract_attr(attributes, "ID"),
      parent_id = extract_attr(attributes, "Parent")
    ),
    n_gaps,
    by = "seqid"
  )) %>%
    filter(start <= gap_end, end >= gap_start) %>%
    mutate(
      overlap_start = pmax(start, gap_start),
      overlap_end = pmin(end, gap_end),
      overlap_bp = overlap_end - overlap_start + 1L,
      overlap_class = case_when(
        gap_start <= start & gap_end >= end ~ "feature_inside_gap",
        start < gap_start & end > gap_end ~ "internal_gap",
        start >= gap_start & start <= gap_end & end > gap_end ~ "left_edge_clipped",
        start < gap_start & end >= gap_start & end <= gap_end ~ "right_edge_clipped",
        TRUE ~ "complex_overlap"
      ),
      feature_group = if_else(
        type %in% c("exon", "CDS"),
        "transcribed_child",
        "parent_span"
      )
    ) %>%
    arrange(match(seqid, name_map$new_name), start, type, gap_start)
}

# Keep implementation-only flags out of user-facing gap reports. The action
# tables below document actual edits/removals separately.
format_gap_overlap_report <- function(x) {
  x %>%
    select(
      seqid, type, feature_id, parent_id,
      start, end, strand, phase,
      gap_start, gap_end, gap_length,
      overlap_start, overlap_end, overlap_bp, overlap_class
    )
}

# A GFF-like export should contain only the conventional nine GFF3 columns.
# Distinct feature_row prevents a feature that meets multiple N-runs from being
# repeated in this subset file.
format_standard_gff_rows <- function(x) {
  x %>%
    distinct(feature_row, .keep_all = TRUE) %>%
    select(
      seqid, source, type, start, end, score,
      strand, phase, attributes
    )
}

gap_overlaps_before_trim <- classify_gap_overlaps(final_gff)

# Move terminal coordinates out of estimated assembly gaps. Internal-gap
# models are identified separately below and removed as complete hierarchies.
edge_trim_plan <- gap_overlaps_before_trim %>%
  filter(
    is_assembly_gap,
    overlap_class %in% c("left_edge_clipped", "right_edge_clipped")
  ) %>%
  mutate(
    old_start = start,
    old_end = end,
    old_phase = phase,
    new_start = if_else(overlap_class == "left_edge_clipped", gap_end + 1L, start),
    new_end = if_else(overlap_class == "right_edge_clipped", gap_start - 1L, end),
    trimmed_bp = if_else(
      overlap_class == "left_edge_clipped",
      new_start - old_start,
      old_end - new_end
    ),
    trims_biological_5prime =
      (strand == "+" & overlap_class == "left_edge_clipped") |
      (strand == "-" & overlap_class == "right_edge_clipped"),
    new_phase = case_when(
      type == "CDS" & trims_biological_5prime ~
        as.character((suppressWarnings(as.integer(old_phase)) - trimmed_bp) %% 3L),
      TRUE ~ old_phase
    ),
    action = case_when(
      overlap_class == "left_edge_clipped" ~
        paste0("moved start from ", old_start, " to ", new_start),
      TRUE ~ paste0("moved end from ", old_end, " to ", new_end)
    ),
    description = paste0(
      type, " ", feature_id, " was terminally clipped by estimated N-gap ",
      seqid, ":", gap_start, "-", gap_end, "; ", action, "."
    )
  )

duplicate_trim_rows <- edge_trim_plan %>% count(feature_row) %>% filter(n > 1L)
if (nrow(duplicate_trim_rows) > 0L) {
  stop(
    nrow(duplicate_trim_rows),
    " features touch more than one terminal assembly gap; automatic trimming is ambiguous."
  )
}

final_gff <- final_gff %>%
  left_join(
    edge_trim_plan %>% select(feature_row, new_start, new_end, new_phase, trimmed_bp),
    by = "feature_row"
  ) %>%
  mutate(
    start = coalesce(new_start, start),
    end = coalesce(new_end, end),
    phase = coalesce(new_phase, phase),
    attributes = if_else(
      !is.na(trimmed_bp),
      append_attribute(attributes, "partial", "true"),
      attributes
    )
  ) %>%
  select(-new_start, -new_end, -new_phase, -trimmed_bp)

# Propagate partial status from trimmed exon/CDS rows to their RNA and gene.
trimmed_rna_ids <- edge_trim_plan %>%
  filter(type %in% c("exon", "CDS"), !is.na(parent_id)) %>%
  pull(parent_id) %>%
  unique()
trimmed_gene_ids <- unique(c(
  edge_trim_plan$parent_gene_id,
  final_gff$parent_gene_id[
    extract_attr(final_gff$attributes, "ID") %in% trimmed_rna_ids
  ]
))
trimmed_gene_ids <- trimmed_gene_ids[!is.na(trimmed_gene_ids)]

final_gff <- final_gff %>%
  mutate(
    current_id = extract_attr(attributes, "ID"),
    attributes = if_else(
      (type %in% transcript_types & current_id %in% trimmed_rna_ids) |
        (type == "gene" & current_id %in% trimmed_gene_ids),
      append_attribute(attributes, "partial", "true"),
      attributes
    )
  ) %>%
  select(-current_id)

# Remove complete gene models when an exon or CDS crosses an internal estimated
# assembly gap. Removing only the intersecting child row would leave a broken
# GFF3 hierarchy and could create an invalid or misleading translation.
internal_gap_models <- gap_overlaps_before_trim %>%
  filter(
    is_assembly_gap,
    type %in% c("exon", "CDS"),
    overlap_class == "internal_gap"
  ) %>%
  distinct(seqid, feature_id, parent_id, parent_gene_id,
           gap_start, gap_end, gap_length, .keep_all = TRUE) %>%
  transmute(
    seqid, gene_id = parent_gene_id, rna_id = parent_id,
    child_type = type, child_id = feature_id,
    gap_start, gap_end, gap_length,
    action = "entire gene model removed",
    description = paste0(
      type, " ", feature_id, " crosses an internal estimated assembly gap of ",
      gap_length, " Ns at ", seqid, ":", gap_start, "-", gap_end,
      "; gene model ", parent_gene_id, " and all of its RNA/child features were removed."
    )
  )

internal_gene_ids <- unique(internal_gap_models$gene_id)
internal_gene_ids <- internal_gene_ids[!is.na(internal_gene_ids)]

removed_internal_gap_features <- final_gff %>%
  filter(parent_gene_id %in% internal_gene_ids) %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    parent_id = extract_attr(attributes, "Parent")
  ) %>%
  select(
    seqid, parent_gene_id, type, start, end, strand,
    feature_id, parent_id, attributes
  )

final_gff <- final_gff %>%
  filter(!parent_gene_id %in% internal_gene_ids)

# Edge-trim audit rows are relevant only for models retained in the final GFF3.
edge_trim_plan <- edge_trim_plan %>%
  filter(!parent_gene_id %in% internal_gene_ids)

# ------------------------------------------------------------
# Remove RNA models containing introns shorter than 10 nt
# ------------------------------------------------------------

# table2asn reports introns implied by adjacent CDS segments. Calculate those
# intervals directly from the retained CDS coordinates after gap processing.
cds_intron_audit <- final_gff %>%
  filter(type == "CDS") %>%
  mutate(
    cds_id = extract_attr(attributes, "ID"),
    rna_id = extract_attr(attributes, "Parent")
  ) %>%
  arrange(parent_gene_id, rna_id, seqid, start, end) %>%
  group_by(parent_gene_id, rna_id, cds_id, seqid, strand) %>%
  mutate(
    previous_cds_start = lag(start),
    previous_cds_end = lag(end),
    intron_start = previous_cds_end + 1L,
    intron_end = start - 1L,
    intron_length = intron_end - intron_start + 1L
  ) %>%
  ungroup() %>%
  filter(!is.na(previous_cds_end), intron_length >= 0L) %>%
  select(
    parent_gene_id, rna_id, cds_id, seqid, strand,
    previous_cds_start, previous_cds_end,
    next_cds_start = start, next_cds_end = end,
    intron_start, intron_end, intron_length
  )

short_intron_models <- cds_intron_audit %>%
  filter(intron_length < 10L) %>%
  left_join(
    transcripts %>%
      transmute(
        rna_id = new_rna_id,
        raw_rna_id = raw_id,
        product,
        product_source
      ),
    by = "rna_id"
  ) %>%
  mutate(
    action = "RNA model and children removed",
    removal_reason = paste0(
      "CDS implies a ", intron_length,
      "-nt intron, below the 10-nt table2asn threshold"
    )
  )

short_intron_rna_ids <- unique(short_intron_models$rna_id)
short_intron_rna_ids <- short_intron_rna_ids[!is.na(short_intron_rna_ids)]

short_intron_gene_ids <- final_gff %>%
  filter(type %in% transcript_types) %>%
  mutate(rna_id = extract_attr(attributes, "ID")) %>%
  filter(rna_id %in% short_intron_rna_ids) %>%
  distinct(parent_gene_id) %>%
  pull(parent_gene_id)

removed_short_intron_features <- final_gff %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    parent_id = extract_attr(attributes, "Parent")
  ) %>%
  filter(
    (type %in% transcript_types & feature_id %in% short_intron_rna_ids) |
      (type %in% c("exon", "CDS") & parent_id %in% short_intron_rna_ids)
  ) %>%
  mutate(removal_reason = "RNA model contains an intron shorter than 10 nt")

if (length(short_intron_rna_ids) > 0L) {
  final_gff <- final_gff %>%
    mutate(
      current_id = extract_attr(attributes, "ID"),
      current_parent = extract_attr(attributes, "Parent")
    ) %>%
    filter(
      !(type %in% transcript_types & current_id %in% short_intron_rna_ids),
      !(type %in% c("exon", "CDS") & current_parent %in% short_intron_rna_ids)
    ) %>%
    select(-current_id, -current_parent)
}

# Remove a gene only when removal of its short-intron RNA leaves no isoforms.
retained_gene_ids_with_rna <- final_gff %>%
  filter(type %in% transcript_types) %>%
  distinct(parent_gene_id) %>%
  pull(parent_gene_id)

orphaned_short_intron_gene_ids <- setdiff(
  short_intron_gene_ids,
  retained_gene_ids_with_rna
)

if (length(orphaned_short_intron_gene_ids) > 0L) {
  removed_short_intron_features <- bind_rows(
    removed_short_intron_features,
    final_gff %>%
      filter(type == "gene", parent_gene_id %in% orphaned_short_intron_gene_ids) %>%
      mutate(
        feature_id = extract_attr(attributes, "ID"),
        parent_id = extract_attr(attributes, "Parent"),
        removal_reason = "gene had no RNA isoforms after short-intron model removal"
      )
  )
  
  final_gff <- final_gff %>%
    filter(!(
      type == "gene" &
        parent_gene_id %in% orphaned_short_intron_gene_ids
    ))
}

cat("\nSHORT-INTRON CURATION\n")
cat("  RNA models removed: ", length(short_intron_rna_ids), "\n", sep = "")
cat(
  "  Genes removed after losing all isoforms: ",
  length(orphaned_short_intron_gene_ids),
  "\n",
  sep = ""
)
if (nrow(short_intron_models) > 0L) {
  print(short_intron_models, n = Inf, width = Inf)
}

# Reconstruct and translate every retained multipart CDS from the renamed FASTA.
# Only the phase on the biological 5-prime CDS segment is removed from the
# concatenated sequence; later segment phases describe junction continuity.
translate_cds_model <- function(model) {
  model_strand <- unique(model$strand)
  model_seqid <- unique(model$seqid)
  
  if (length(model_strand) != 1L || length(model_seqid) != 1L) {
    return(tibble(
      cds_nt_length = NA_integer_, translated_nt_length = NA_integer_,
      frame_remainder = NA_integer_, protein_length = NA_integer_,
      ambiguous_aa = NA_integer_, terminal_stop = NA,
      internal_stop_count = NA_integer_, internal_stop_positions = NA_character_,
      translation_error = "CDS spans multiple sequences or strands"
    ))
  }
  
  model <- if (model_strand == "+") {
    arrange(model, start, end)
  } else {
    arrange(model, desc(end), desc(start))
  }
  
  pieces <- map2(model$start, model$end, function(s, e) {
    piece <- subseq(fa[[model_seqid]], start = s, end = e)
    if (model_strand == "-") reverseComplement(piece) else piece
  })
  
  cds_sequence <- do.call(xscat, pieces)
  first_phase <- suppressWarnings(as.integer(model$phase[1]))
  if (is.na(first_phase)) first_phase <- 0L
  
  if (first_phase > 0L && length(cds_sequence) > first_phase) {
    cds_sequence <- subseq(cds_sequence, start = first_phase + 1L)
  }
  
  cds_nt_length <- length(cds_sequence)
  frame_remainder <- cds_nt_length %% 3L
  translated_nt_length <- cds_nt_length - frame_remainder
  
  if (translated_nt_length < 3L) {
    return(tibble(
      cds_nt_length, translated_nt_length, frame_remainder,
      protein_length = 0L, ambiguous_aa = 0L, terminal_stop = FALSE,
      internal_stop_count = 0L, internal_stop_positions = NA_character_,
      translation_error = "CDS is shorter than one complete codon"
    ))
  }
  
  coding_sequence <- subseq(cds_sequence, start = 1L, end = translated_nt_length)
  protein <- suppressWarnings(translate(coding_sequence, if.fuzzy.codon = "X"))
  amino_acids <- strsplit(as.character(protein), "", fixed = TRUE)[[1]]
  stop_positions <- which(amino_acids == "*")
  terminal_stop <- length(stop_positions) > 0L &&
    tail(stop_positions, 1L) == length(amino_acids)
  internal_positions <- stop_positions[stop_positions < length(amino_acids)]
  
  tibble(
    cds_nt_length,
    translated_nt_length,
    frame_remainder,
    protein_length = length(amino_acids),
    ambiguous_aa = sum(amino_acids == "X"),
    terminal_stop,
    internal_stop_count = length(internal_positions),
    internal_stop_positions = if (
      length(internal_positions) == 0L
    ) NA_character_ else paste(internal_positions, collapse = ","),
    translation_error = NA_character_
  )
}

# Collect genomic and partial-status context for every CDS model.
cds_model_context <- final_gff %>%
  filter(type == "CDS") %>%
  mutate(
    cds_id = extract_attr(attributes, "ID"),
    rna_id = extract_attr(attributes, "Parent"),
    cds_partial = has_attr_flag(attributes, "partial")
  ) %>%
  group_by(parent_gene_id, rna_id, cds_id) %>%
  summarise(
    seqid = seqid[[1L]],
    cds_start = min(start),
    cds_end = max(end),
    strand = strand[[1L]],
    cds_segments = dplyr::n(),
    cds_partial = any(cds_partial),
    .groups = "drop"
  )

# Translate each retained CDS.
cds_translation_audit <- final_gff %>%
  filter(type == "CDS") %>%
  mutate(
    cds_id = extract_attr(attributes, "ID"),
    rna_id = extract_attr(attributes, "Parent")
  ) %>%
  group_by(parent_gene_id, rna_id, cds_id) %>%
  group_modify(~ translate_cds_model(.x)) %>%
  ungroup() %>%
  
  # Add genomic coordinates and partial status.
  left_join(
    cds_model_context,
    by = c("parent_gene_id", "rna_id", "cds_id")
  ) %>%
  
  # Add the original identifiers and functional annotations.
  left_join(
    transcripts %>%
      transmute(
        rna_id = new_rna_id,
        raw_rna_id = raw_id,
        transcript_type = type,
        product,
        product_source,
        manual_product,
        original_product
      ),
    by = "rna_id"
  ) %>%
  
  mutate(
    locus_tag = unname(gene_locus_lookup[parent_gene_id])
  ) %>%
  
  select(
    locus_tag,
    parent_gene_id,
    rna_id,
    raw_rna_id,
    cds_id,
    seqid,
    cds_start,
    cds_end,
    strand,
    cds_segments,
    cds_partial,
    product,
    product_source,
    manual_product,
    original_product,
    cds_nt_length,
    translated_nt_length,
    frame_remainder,
    protein_length,
    ambiguous_aa,
    terminal_stop,
    internal_stop_count,
    internal_stop_positions,
    translation_error
  )

# Includes both internal stops and models that could not be translated.
internal_stop_models <- cds_translation_audit %>%
  filter(
    internal_stop_count > 0L |
      !is.na(translation_error)
  )

# Dedicated list restricted to actual internal-stop proteins.
suspect_internal_stop_proteins <- cds_translation_audit %>%
  filter(internal_stop_count > 0L) %>%
  mutate(
    suspect_reason = paste0(
      internal_stop_count,
      if_else(
        internal_stop_count == 1L,
        " internal stop codon",
        " internal stop codons"
      ),
      " at amino-acid position",
      if_else(internal_stop_count == 1L, " ", "s "),
      internal_stop_positions
    ),
    curation_action = "review",
    curator_note = NA_character_
  ) %>%
  arrange(
    match(seqid, name_map$new_name),
    cds_start,
    rna_id
  )

# Write a standalone, easily searchable report.
write.table(
  suspect_internal_stop_proteins,
  file = output_internal_stops_path,
  sep = "\t",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  na = ""
)

cat("\nCDS TRANSLATION CHECK\n")
cat(
  "  CDS models translated: ",
  nrow(cds_translation_audit),
  "\n",
  sep = ""
)
cat(
  "  Proteins with internal stop codons: ",
  nrow(suspect_internal_stop_proteins),
  "\n",
  sep = ""
)
cat(
  "  Other translation errors: ",
  sum(
    !is.na(cds_translation_audit$translation_error) &
      cds_translation_audit$internal_stop_count == 0L
  ),
  "\n",
  sep = ""
)

if (nrow(suspect_internal_stop_proteins) > 0L) {
  print(
    suspect_internal_stop_proteins %>%
      select(
        locus_tag,
        raw_rna_id,
        rna_id,
        cds_id,
        seqid,
        cds_start,
        cds_end,
        strand,
        product,
        protein_length,
        frame_remainder,
        internal_stop_count,
        internal_stop_positions,
        suspect_reason
      ),
    n = Inf,
    width = Inf
  )
}

cat(
  "  Suspect-protein report: ",
  output_internal_stops_path,
  "\n",
  sep = ""
)

# ------------------------------------------------------------
# Remove complete genes containing internal-stop CDS models
# ------------------------------------------------------------

internal_stop_gene_ids <- suspect_internal_stop_proteins %>%
  filter(internal_stop_count > 0L) %>%
  pull(parent_gene_id) %>%
  unique()

internal_stop_gene_ids <- internal_stop_gene_ids[
  !is.na(internal_stop_gene_ids)
]

# Record every feature that will be removed.
removed_internal_stop_features <- final_gff %>%
  filter(parent_gene_id %in% internal_stop_gene_ids) %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    parent_id = extract_attr(attributes, "Parent"),
    removal_reason = paste0(
      "complete gene removed because one or more CDS models ",
      "contain internal stop codons"
    )
  ) %>%
  select(
    seqid,
    parent_gene_id,
    type,
    start,
    end,
    strand,
    feature_id,
    parent_id,
    removal_reason,
    attributes
  )

removed_internal_stop_genes <- suspect_internal_stop_proteins %>%
  filter(parent_gene_id %in% internal_stop_gene_ids) %>%
  group_by(parent_gene_id, locus_tag) %>%
  summarise(
    affected_rna_ids = paste(unique(rna_id), collapse = ","),
    raw_rna_ids = paste(unique(raw_rna_id), collapse = ","),
    products = paste(unique(product), collapse = "; "),
    total_internal_stops = sum(internal_stop_count),
    stop_positions = paste(
      paste0(rna_id, ":", internal_stop_positions),
      collapse = "; "
    ),
    removal_action = "complete gene hierarchy removed",
    .groups = "drop"
  )

# Remove the complete hierarchy from the final GFF.
final_gff <- final_gff %>%
  filter(!parent_gene_id %in% internal_stop_gene_ids)

# Synchronize the intermediate hierarchy tables used by preflight.
gene_rows <- gene_rows %>%
  filter(!new_gene_id %in% internal_stop_gene_ids)

rna_rows <- rna_rows %>%
  filter(!new_gene_parent %in% internal_stop_gene_ids)

subfeatures <- subfeatures %>%
  filter(!parent_gene_id %in% internal_stop_gene_ids)

# These models are no longer unresolved because they are absent from final_gff.
# Translation failures unrelated to the removed internal-stop genes remain
# fatal and continue to require review.
internal_stop_models <- internal_stop_models %>%
  filter(!parent_gene_id %in% internal_stop_gene_ids)

cat("\nREMOVED INTERNAL-STOP GENES\n")
cat(
  "  Complete genes removed: ",
  length(internal_stop_gene_ids),
  "\n",
  sep = ""
)
cat(
  "  Total GFF3 hierarchy features removed: ",
  nrow(removed_internal_stop_features),
  "\n",
  sep = ""
)

if (nrow(removed_internal_stop_genes) > 0L) {
  print(
    removed_internal_stop_genes,
    n = Inf,
    width = Inf
  )
}

gap_overlaps <- classify_gap_overlaps(final_gff)

write.table(
  format_standard_gff_rows(gap_overlaps),
  file = output_gap_overlaps_path,
  sep = "\t",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  na = "."
)

child_gap_overlaps <- gap_overlaps %>%
  filter(
    feature_group == "transcribed_child",
    is_assembly_gap,
    overlap_class != "internal_gap"
  )

cat("\nGAP OVERLAP SUMMARY\n")
if (nrow(gap_overlaps) == 0L) {
  cat("  No annotation features overlap N-runs.\n")
} else {
  print(
    gap_overlaps %>%
      count(feature_group, type, overlap_class, name = "overlaps") %>%
      arrange(feature_group, type, overlap_class),
    n = Inf
  )
}

cat("\nAUTOMATIC EDGE TRIMS\n")
if (nrow(edge_trim_plan) == 0L) {
  cat("  No terminal feature coordinates required trimming.\n")
} else {
  print(
    edge_trim_plan %>%
      select(seqid, type, feature_id, parent_id, gap_start, gap_end,
             trimmed_bp, old_start, old_end, new_start, new_end,
             old_phase, new_phase, description),
    n = Inf,
    width = Inf
  )
}

cat("\nREMOVED INTERNAL ASSEMBLY-GAP MODELS\n")
if (nrow(internal_gap_models) == 0L) {
  cat("  No exon/CDS models cross an internal estimated assembly gap.\n")
} else {
  cat("  Gene models removed: ", length(internal_gene_ids), "\n", sep = "")
  cat("  Total hierarchy features removed: ",
      nrow(removed_internal_gap_features), "\n", sep = "")
  print(internal_gap_models, n = Inf, width = Inf)
}

# ------------------------------------------------------------
# Final reconciliation of retained RNA and gene boundaries
# ------------------------------------------------------------

cat("\nFINAL HIERARCHY RECONCILIATION\n")

# Reconstruct the implementation-only parent_gene_id column from the retained
# GFF3 hierarchy. This makes the reconciliation independent of whether an
# earlier join/filter operation retained that helper column.
retained_rna_gene_map <- final_gff %>%
  filter(type %in% transcript_types) %>%
  transmute(
    rna_id = extract_attr(attributes, "ID"),
    gene_id = extract_attr(attributes, "Parent")
  ) %>%
  filter(!is.na(rna_id), !is.na(gene_id)) %>%
  distinct(rna_id, .keep_all = TRUE)

retained_rna_gene_lookup <- setNames(
  retained_rna_gene_map$gene_id,
  retained_rna_gene_map$rna_id
)

final_gff <- final_gff %>%
  mutate(
    hierarchy_id = extract_attr(attributes, "ID"),
    hierarchy_parent = extract_attr(attributes, "Parent"),
    parent_gene_id = case_when(
      type == "gene" ~ hierarchy_id,
      type %in% transcript_types ~ hierarchy_parent,
      type %in% c("exon", "CDS") ~
        unname(retained_rna_gene_lookup[hierarchy_parent]),
      TRUE ~ NA_character_
    )
  ) %>%
  select(-hierarchy_id, -hierarchy_parent)

if (any(is.na(final_gff$parent_gene_id))) {
  unresolved_gene_parent_rows <- final_gff %>%
    filter(is.na(parent_gene_id)) %>%
    mutate(
      feature_id = extract_attr(attributes, "ID"),
      parent_id = extract_attr(attributes, "Parent")
    )
  
  stop(
    nrow(unresolved_gene_parent_rows),
    " retained GFF3 feature(s) could not be resolved to a parent gene."
  )
}

cat("  Parent-gene assignments reconstructed: ", nrow(final_gff), " feature rows\n", sep = "")

final_rna_bounds <- final_gff %>%
  filter(type %in% c("exon", "CDS")) %>%
  mutate(
    rna_id = extract_attr(attributes, "Parent")
  ) %>%
  group_by(rna_id) %>%
  summarise(
    final_rna_start = min(start),
    final_rna_end = max(end),
    final_rna_seqid = dplyr::first(seqid),
    final_rna_strand = dplyr::first(strand),
    seqid_count = n_distinct(seqid),
    strand_count = n_distinct(strand),
    .groups = "drop"
  )

if (
  any(final_rna_bounds$seqid_count != 1L) ||
  any(final_rna_bounds$strand_count != 1L)
) {
  stop("A retained RNA has children on multiple sequences or strands.")
}

final_gff <- final_gff %>%
  mutate(
    feature_id = extract_attr(attributes, "ID")
  ) %>%
  left_join(
    final_rna_bounds,
    by = c("feature_id" = "rna_id")
  ) %>%
  mutate(
    start = if_else(
      type %in% transcript_types & !is.na(final_rna_start),
      final_rna_start,
      start
    ),
    end = if_else(
      type %in% transcript_types & !is.na(final_rna_end),
      final_rna_end,
      end
    ),
    strand = if_else(
      type %in% transcript_types & !is.na(final_rna_strand),
      final_rna_strand,
      strand
    )
  ) %>%
  select(
    -feature_id,
    -final_rna_start,
    -final_rna_end,
    -final_rna_seqid,
    -final_rna_strand,
    -seqid_count,
    -strand_count
  )

final_gene_bounds <- final_gff %>%
  filter(type %in% transcript_types) %>%
  group_by(parent_gene_id) %>%
  summarise(
    final_gene_start = min(start),
    final_gene_end = max(end),
    final_gene_seqid = dplyr::first(seqid),
    final_gene_strand = dplyr::first(strand),
    seqid_count = n_distinct(seqid),
    strand_count = n_distinct(strand),
    .groups = "drop"
  )

if (
  any(final_gene_bounds$seqid_count != 1L) ||
  any(final_gene_bounds$strand_count != 1L)
) {
  stop("A retained gene has RNA isoforms on multiple sequences or strands.")
}

final_gff <- final_gff %>%
  left_join(
    final_gene_bounds,
    by = "parent_gene_id"
  ) %>%
  mutate(
    start = if_else(
      type == "gene",
      final_gene_start,
      start
    ),
    end = if_else(
      type == "gene",
      final_gene_end,
      end
    ),
    strand = if_else(
      type == "gene",
      final_gene_strand,
      strand
    )
  ) %>%
  select(
    -final_gene_start,
    -final_gene_end,
    -final_gene_seqid,
    -final_gene_strand,
    -seqid_count,
    -strand_count
  )

# Synchronize the tables used by preflight.
gene_rows <- final_gff %>%
  filter(type == "gene") %>%
  mutate(
    new_gene_id = extract_attr(attributes, "ID")
  )

rna_rows <- final_gff %>%
  filter(type %in% transcript_types) %>%
  mutate(
    new_rna_id = extract_attr(attributes, "ID"),
    new_gene_parent = extract_attr(attributes, "Parent")
  )

subfeatures <- final_gff %>%
  filter(type %in% c("exon", "CDS")) %>%
  mutate(
    new_feature_id = extract_attr(attributes, "ID"),
    new_rna_parent = extract_attr(attributes, "Parent")
  )

# Detect the table2asn "Bad Gene Strand" pattern: a retained gene overlaps a
# feature belonging to a different gene on the opposite strand. Detected pairs
# are subsequently resolved using the curator-selected gene-span length rule.
gene_overlap_intervals <- final_gff %>%
  filter(type == "gene") %>%
  transmute(
    seqid,
    gene_id = extract_attr(attributes, "ID"),
    gene_start = start,
    gene_end = end,
    gene_strand = strand
  )

opposite_strand_feature_intervals <- final_gff %>%
  filter(type %in% c(transcript_types, "CDS")) %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    feature_parent = extract_attr(attributes, "Parent")
  ) %>%
  group_by(
    seqid, parent_gene_id, type, feature_id, feature_parent, strand
  ) %>%
  summarise(
    feature_start = min(start),
    feature_end = max(end),
    .groups = "drop"
  ) %>%
  dplyr::rename(
    feature_gene_id = parent_gene_id,
    feature_type = type,
    feature_strand = strand
  )

opposite_strand_gene_feature_conflicts <- suppressWarnings(inner_join(
  gene_overlap_intervals,
  opposite_strand_feature_intervals,
  by = "seqid"
)) %>%
  filter(
    gene_id != feature_gene_id,
    gene_strand != feature_strand,
    # The table2asn BAD_GENE_STRAND cases in this assembly are containment
    # conflicts that also share an exact interval boundary. Requiring both
    # properties excludes ordinary partial overlaps and nested antisense genes.
    (
      gene_start <= feature_start & gene_end >= feature_end
    ) |
      (
        feature_start <= gene_start & feature_end >= gene_end
      ),
    gene_start == feature_start |
      gene_start == feature_end |
      gene_end == feature_start |
      gene_end == feature_end
  ) %>%
  group_by(
    seqid, gene_id, gene_start, gene_end, gene_strand,
    feature_gene_id, feature_strand
  ) %>%
  summarise(
    feature_types = paste(sort(unique(feature_type)), collapse = ","),
    feature_ids = paste(sort(unique(feature_id)), collapse = ","),
    feature_start = min(feature_start),
    feature_end = max(feature_end),
    .groups = "drop"
  ) %>%
  mutate(
    overlap_start = pmax(gene_start, feature_start),
    overlap_end = pmin(gene_end, feature_end),
    overlap_length = overlap_end - overlap_start + 1L,
    shared_boundary = case_when(
      gene_start == feature_start ~ paste0("shared start: ", gene_start),
      gene_start == feature_end ~ paste0("gene start/feature end: ", gene_start),
      gene_end == feature_start ~ paste0("gene end/feature start: ", gene_end),
      gene_end == feature_end ~ paste0("shared end: ", gene_end),
      TRUE ~ NA_character_
    ),
    containment_class = case_when(
      gene_start <= feature_start & gene_end >= feature_end ~
        "gene contains opposite-strand feature",
      feature_start <= gene_start & feature_end >= gene_end ~
        "opposite-strand feature contains gene",
      TRUE ~ "unexpected"
    ),
    action = "evaluate with gene-span length rule"
  ) %>%
  arrange(
    match(seqid, name_map$new_name),
    gene_start,
    feature_start,
    gene_id,
    feature_gene_id
  )

# Collapse reciprocal/directional rows to one record per unordered gene pair.
# The detailed table above is retained because table2asn can report more than
# one offending feature for the same biological pair.
opposite_strand_gene_pair_conflicts <- opposite_strand_gene_feature_conflicts %>%
  mutate(
    gene_1_id = pmin(gene_id, feature_gene_id),
    gene_2_id = pmax(gene_id, feature_gene_id)
  ) %>%
  group_by(seqid, gene_1_id, gene_2_id) %>%
  summarise(
    shared_boundaries = paste(sort(unique(shared_boundary)), collapse = "; "),
    feature_level_conflict_rows = n(),
    .groups = "drop"
  ) %>%
  left_join(
    gene_overlap_intervals %>%
      dplyr::rename(
        gene_1_id = gene_id,
        gene_1_start = gene_start,
        gene_1_end = gene_end,
        gene_1_strand = gene_strand
      ),
    by = c("seqid", "gene_1_id")
  ) %>%
  left_join(
    gene_overlap_intervals %>%
      dplyr::rename(
        gene_2_id = gene_id,
        gene_2_start = gene_start,
        gene_2_end = gene_end,
        gene_2_strand = gene_strand
      ),
    by = c("seqid", "gene_2_id")
  ) %>%
  mutate(
    overlap_start = pmax(gene_1_start, gene_2_start),
    overlap_end = pmin(gene_1_end, gene_2_end),
    overlap_length = overlap_end - overlap_start + 1L,
    action = "apply gene-span length rule"
  ) %>%
  arrange(
    match(seqid, name_map$new_name),
    gene_1_start,
    gene_2_start,
    gene_1_id,
    gene_2_id
  )

# Resolve each table2asn BAD_GENE_STRAND pair using the curator-selected rule:
# retain the gene with the longer genomic span and remove the complete hierarchy
# of the shorter gene. Equal-length pairs are not changed automatically.
opposite_strand_gene_removal_plan <- opposite_strand_gene_pair_conflicts %>%
  mutate(
    gene_1_length = gene_1_end - gene_1_start + 1L,
    gene_2_length = gene_2_end - gene_2_start + 1L,
    retained_gene_id = case_when(
      gene_1_length > gene_2_length ~ gene_1_id,
      gene_2_length > gene_1_length ~ gene_2_id,
      TRUE ~ NA_character_
    ),
    removed_gene_id = case_when(
      gene_1_length < gene_2_length ~ gene_1_id,
      gene_2_length < gene_1_length ~ gene_2_id,
      TRUE ~ NA_character_
    ),
    resolution = case_when(
      !is.na(removed_gene_id) ~
        "shorter opposite-strand gene hierarchy removed; longer gene retained",
      TRUE ~ "equal gene spans; manual review required"
    )
  )

opposite_strand_removed_gene_ids <- opposite_strand_gene_removal_plan %>%
  filter(!is.na(removed_gene_id)) %>%
  pull(removed_gene_id) %>%
  unique()

opposite_strand_removal_reason_lookup <- setNames(
  paste0(
    "removed as the shorter member of an opposite-strand containment pair; retained ",
    opposite_strand_gene_removal_plan$retained_gene_id
  ),
  opposite_strand_gene_removal_plan$removed_gene_id
)

removed_opposite_strand_features <- final_gff %>%
  filter(parent_gene_id %in% opposite_strand_removed_gene_ids) %>%
  mutate(
    feature_id = extract_attr(attributes, "ID"),
    parent_id = extract_attr(attributes, "Parent"),
    removal_reason = unname(
      opposite_strand_removal_reason_lookup[parent_gene_id]
    )
  ) %>%
  select(
    seqid, parent_gene_id, type, start, end, strand,
    feature_id, parent_id, removal_reason, attributes
  )

if (length(opposite_strand_removed_gene_ids) > 0L) {
  final_gff <- final_gff %>%
    filter(!parent_gene_id %in% opposite_strand_removed_gene_ids)
}

# Retain only conflicts that could not be resolved by the length rule, such as
# a pair with identical genomic spans.
remaining_opposite_strand_gene_feature_conflicts <-
  opposite_strand_gene_feature_conflicts %>%
  filter(
    !gene_id %in% opposite_strand_removed_gene_ids,
    !feature_gene_id %in% opposite_strand_removed_gene_ids
  )

remaining_opposite_strand_gene_pair_conflicts <-
  opposite_strand_gene_pair_conflicts %>%
  filter(
    !gene_1_id %in% opposite_strand_removed_gene_ids,
    !gene_2_id %in% opposite_strand_removed_gene_ids
  )

# Re-synchronize all hierarchy and gap-overlap tables after complete-gene
# removal so that final validation and exports describe only retained models.
gene_rows <- final_gff %>%
  filter(type == "gene") %>%
  mutate(new_gene_id = extract_attr(attributes, "ID"))

rna_rows <- final_gff %>%
  filter(type %in% transcript_types) %>%
  mutate(
    new_rna_id = extract_attr(attributes, "ID"),
    new_gene_parent = extract_attr(attributes, "Parent")
  )

subfeatures <- final_gff %>%
  filter(type %in% c("exon", "CDS")) %>%
  mutate(
    new_feature_id = extract_attr(attributes, "ID"),
    new_rna_parent = extract_attr(attributes, "Parent")
  )

gap_overlaps <- classify_gap_overlaps(final_gff)
child_gap_overlaps <- gap_overlaps %>%
  filter(
    feature_group == "transcribed_child",
    is_assembly_gap,
    overlap_class != "internal_gap"
  )

write.table(
  format_standard_gff_rows(gap_overlaps),
  file = output_gap_overlaps_path,
  sep = "\t",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  na = "."
)

cat("\nAUTOMATIC OPPOSITE-STRAND CONFLICT RESOLUTION\n")
cat(
  "  Shorter gene hierarchies removed: ",
  length(opposite_strand_removed_gene_ids),
  "\n",
  sep = ""
)
cat(
  "  Total hierarchy features removed: ",
  nrow(removed_opposite_strand_features),
  "\n",
  sep = ""
)
cat(
  "  Unresolved equal-length gene pairs: ",
  nrow(remaining_opposite_strand_gene_pair_conflicts),
  "\n",
  sep = ""
)

if (nrow(opposite_strand_gene_removal_plan) > 0L) {
  print(opposite_strand_gene_removal_plan, n = Inf, width = Inf)
}

# ------------------------------------------------------------
# 9. Submission preflight checks
# ------------------------------------------------------------

fasta_lengths <- setNames(width(fa), names(fa))

coordinate_errors <- final_gff %>%
  mutate(sequence_length = unname(fasta_lengths[seqid])) %>%
  filter(
    is.na(start) | is.na(end) | is.na(sequence_length) |
      start < 1L | end < start | end > sequence_length
  )

if (nrow(coordinate_errors) > 0L) {
  stop(nrow(coordinate_errors), " features have invalid/out-of-bounds coordinates.")
}

gene_intervals <- gene_rows %>%
  select(new_gene_id, gene_seqid = seqid, gene_start = start,
         gene_end = end, gene_strand = strand)

rna_containment_errors <- rna_rows %>%
  left_join(gene_intervals, by = c("new_gene_parent" = "new_gene_id")) %>%
  filter(
    seqid != gene_seqid | start < gene_start | end > gene_end |
      strand != gene_strand
  )

rna_intervals <- rna_rows %>%
  select(new_rna_id, rna_seqid = seqid, rna_start = start,
         rna_end = end, rna_strand = strand)

subfeature_containment_errors <- subfeatures %>%
  left_join(rna_intervals, by = c("new_rna_parent" = "new_rna_id")) %>%
  filter(
    seqid != rna_seqid | start < rna_start | end > rna_end |
      strand != rna_strand
  )

control_character_errors <- final_gff %>%
  filter(
    str_detect(attributes, "[\\r\\n\\t]") |
      str_detect(attributes, regex("%0A|%0D|%09", ignore_case = TRUE))
  )

all_ids <- extract_attr(final_gff$attributes, "ID")
duplicate_ids <- unique(all_ids[duplicated(all_ids) & !str_starts(all_ids, "cds_rna_")])

# Multipart CDS rows intentionally reuse one ID per RNA.
unexpected_duplicate_ids <- duplicate_ids[
  !duplicate_ids %in% unique(subfeatures$new_feature_id[subfeatures$type == "CDS"])
]

fasta_ids <- names(fa)
gff_ids <- unique(final_gff$seqid)
missing_fasta_ids <- setdiff(gff_ids, fasta_ids)

fatal_messages <- character()
if (nrow(rna_containment_errors) > 0L) {
  fatal_messages <- c(fatal_messages, paste(nrow(rna_containment_errors), "RNA/gene containment or strand conflicts"))
}
if (nrow(subfeature_containment_errors) > 0L) {
  fatal_messages <- c(fatal_messages, paste(nrow(subfeature_containment_errors), "subfeature/RNA containment or strand conflicts"))
}
if (nrow(rna_identity_conflicts) > 0L) {
  fatal_messages <- c(fatal_messages, paste(nrow(rna_identity_conflicts), "RNA/gene sequence or strand conflicts"))
}
if (nrow(subfeature_identity_conflicts) > 0L) {
  fatal_messages <- c(fatal_messages, paste(nrow(subfeature_identity_conflicts), "subfeature/RNA sequence or strand conflicts"))
}
if (nrow(control_character_errors) > 0L) {
  fatal_messages <- c(fatal_messages, paste(nrow(control_character_errors), "attributes containing control characters"))
}
if (length(unexpected_duplicate_ids) > 0L) {
  fatal_messages <- c(fatal_messages, paste(length(unexpected_duplicate_ids), "unexpected duplicate feature IDs"))
}
if (length(missing_fasta_ids) > 0L) {
  fatal_messages <- c(fatal_messages, paste(length(missing_fasta_ids), "GFF seqids absent from FASTA"))
}
if (nrow(remaining_opposite_strand_gene_pair_conflicts) > 0L) {
  fatal_messages <- c(
    fatal_messages,
    paste(
      nrow(remaining_opposite_strand_gene_pair_conflicts),
      "unresolved equal-length opposite-strand gene-pair conflicts sharing an exact boundary",
      paste0(
        "(", nrow(remaining_opposite_strand_gene_feature_conflicts),
        " feature-level table2asn Bad Gene Strand rows)"
      )
    )
  )
}
if (nrow(child_gap_overlaps) > 0L) {
  fatal_messages <- c(
    fatal_messages,
    paste(
      nrow(child_gap_overlaps),
      "unresolved exon/CDS-to-assembly-gap overlaps after automatic edge trimming"
    )
  )
}
if (nrow(unresolved_trna_annotations) > 0L) {
  fatal_messages <- c(
    fatal_messages,
    paste(
      nrow(unresolved_trna_annotations),
      "tRNA features lack an unambiguous tRNAscan-SE amino-acid assignment"
    )
  )
}
if (nrow(internal_stop_models) > 0L) {
  fatal_messages <- c(
    fatal_messages,
    paste(
      nrow(internal_stop_models),
      "CDS models contain internal stop codons or could not be translated"
    )
  )
}

retained_rna_ids <- final_gff %>%
  filter(type %in% transcript_types) %>%
  transmute(new_rna_id = extract_attr(attributes, "ID")) %>%
  pull(new_rna_id)

review_fallback_products <- transcripts %>%
  filter(new_rna_id %in% retained_rna_ids) %>%
  filter(product_source == "automatic fallback") %>%
  select(
    raw_id, new_rna_id, type, seqid, start, end,
    original_product, manual_product, product
  )

review_product_repairs <- transcripts %>%
  filter(new_rna_id %in% retained_rna_ids) %>%
  filter(product_was_repaired) %>%
  select(
    raw_id, new_rna_id, type, seqid, start, end, product_source,
    manual_product, original_product, selected_product,
    product, product_repair_reason
  )

review_suspect_products <- transcripts %>%
  filter(new_rna_id %in% retained_rna_ids) %>%
  mutate(remaining_issue = remaining_product_issues(product)) %>%
  filter(!is.na(remaining_issue)) %>%
  select(
    raw_id, new_rna_id, type, seqid, start, end, product_source,
    manual_product, selected_product, product, remaining_issue
  )

# One row per retained RNA for manual product curation. This collapses the
# duplicate mRNA/CDS entries produced by table2asn while preserving the source
# annotation and an explicit place for a curator decision.
review_product_curation <- transcripts %>%
  filter(new_rna_id %in% retained_rna_ids) %>%
  mutate(
    curation_reason = product_curation_reasons(product),
    suggested_action = case_when(
      product == "hypothetical protein" ~
        "retain as hypothetical unless independent functional evidence is available",
      str_detect(
        replace_na(curation_reason, ""),
        regex("organism-specific|clone identifier", ignore_case = TRUE)
      ) ~ "replace with a supported functional name or hypothetical protein",
      TRUE ~ "verify product wording and retain if biologically supported"
    ),
    curator_decision = NA_character_,
    curator_note = NA_character_
  ) %>%
  filter(!is.na(curation_reason)) %>%
  select(
    raw_id, new_rna_id, new_gene_parent, type, seqid, start, end,
    product_source, manual_product, original_product, selected_product,
    product, curation_reason, suggested_action,
    curator_decision, curator_note
  ) %>%
  arrange(match(seqid, name_map$new_name), start, new_rna_id)

# One row per RNA for table2asn's broad numeric-product warning. The report
# separates likely established numbered families from identifier-like labels,
# so a curator can resolve warnings without deleting valid nomenclature.
review_numeric_products <- transcripts %>%
  filter(new_rna_id %in% retained_rna_ids) %>%
  mutate(
    numeric_tokens = extract_numeric_tokens(product),
    numeric_review_class = numeric_product_review_class(product),
    suggested_action = case_when(
      str_detect(
        replace_na(numeric_review_class, ""),
        regex("established numbered", ignore_case = TRUE)
      ) ~ "verify against an authoritative source; retain when supported",
      str_detect(
        replace_na(numeric_review_class, ""),
        regex("database, clone, or systematic", ignore_case = TRUE)
      ) ~ "replace the identifier with a supported description or hypothetical protein",
      TRUE ~ "verify that the number is part of the accepted protein name"
    ),
    curator_decision = NA_character_,
    curator_note = NA_character_
  ) %>%
  filter(!is.na(numeric_review_class)) %>%
  select(
    raw_id, new_rna_id, new_gene_parent, seqid, start, end,
    product_source, selected_product, product, numeric_tokens,
    numeric_review_class, suggested_action, curator_decision, curator_note
  ) %>%
  arrange(match(seqid, name_map$new_name), start, new_rna_id)

fatal_product_errors <- review_suspect_products %>%
  filter(str_detect(
    remaining_issue,
    regex(
      "unmatched bracket/parenthesis|partial/fragment|evolutionary relationship|COG identifier|underscore|no letters",
      ignore_case = TRUE
    )
  ))

if (nrow(fatal_product_errors) > 0L) {
  fatal_messages <- c(
    fatal_messages,
    paste(nrow(fatal_product_errors), "product names still contain fatal NCBI formatting issues")
  )
}

review_workbook <- list(
  Sequence_Name_Map = name_map,
  N_Gaps = n_gaps,
  Gap_Overlaps_Before_Trim = format_gap_overlap_report(gap_overlaps_before_trim),
  Gap_Edge_Trims = edge_trim_plan %>%
    select(-parent_gene_id),
  Internal_Gap_Models = internal_gap_models,
  Removed_Internal_Gap_Features = removed_internal_gap_features,
  Annotation_Gap_Overlaps = format_gap_overlap_report(gap_overlaps),
  Child_Gap_Overlaps = format_gap_overlap_report(child_gap_overlaps),
  Removed_Sequences = removed_sequences,
  Excluded_GFF_SeqIDs = unmapped_gff_seqids,
  Removed_GFF_Features = removed_gff_features,
  Product_Fallbacks = review_fallback_products,
  Product_Name_Repairs = review_product_repairs,
  Suspect_Products = review_suspect_products,
  Product_Curation_One_Per_RNA = review_product_curation,
  Numeric_Product_Review = review_numeric_products,
  Fatal_Product_Issues = fatal_product_errors,
  Ambiguous_Product_Keys = ambiguous_clean_queries,
  Exon_CDS_Adjustments = exon_cds_adjustments,
  RNA_Bound_Adjustments = rna_bound_adjustments,
  Gene_Bound_Adjustments = gene_bound_adjustments,
  CDS_Intron_Audit = cds_intron_audit,
  Short_Intron_Models = short_intron_models,
  Removed_Short_Intron_Features = removed_short_intron_features,
  CDS_Translation_Audit = cds_translation_audit,
  RNA_Gene_Conflicts = rna_containment_errors,
  Subfeature_RNA_Conflicts = subfeature_containment_errors,
  RNA_Identity_Conflicts = rna_identity_conflicts,
  Subfeature_Identity_Conflicts = subfeature_identity_conflicts,
  Opposite_Strand_Gene_Pairs = opposite_strand_gene_pair_conflicts,
  Opposite_Strand_Conflicts = opposite_strand_gene_feature_conflicts,
  Opposite_Strand_Removal_Plan = opposite_strand_gene_removal_plan,
  Removed_OppStrand_Features = removed_opposite_strand_features,
  Remaining_Opposite_Strand_Pairs =
    remaining_opposite_strand_gene_pair_conflicts,
  Invalid_Original_Phases = invalid_original_phases,
  Annotation = annotation_xlsx, 
  Suspect_Internal_Stop_Proteins = suspect_internal_stop_proteins,
  Removed_Internal_Stop_Genes = removed_internal_stop_genes,
  Removed_Internal_Stop_Features = removed_internal_stop_features,
  Internal_Stop_Models = internal_stop_models,
  tRNA_Annotation_Audit = trna_annotation_audit,
  Unresolved_tRNAs = unresolved_trna_annotations,
  Removed_Unassigned_tRNAs = removed_unassigned_trna_features,
  Unused_tRNAscan_Calls = unused_trnascan_calls
)

write.xlsx(review_workbook, output_xlsx_path, overwrite = TRUE)

if (length(fatal_messages) > 0L) {
  stop(
    "GFF3 preflight failed:\n- ",
    paste(fatal_messages, collapse = "\n- "),
    "\nReview: ", output_xlsx_path
  )
}

# ------------------------------------------------------------
# 10. Write GFF3 and validate physical formatting
# ------------------------------------------------------------

sequence_region_lines <- paste(
  "##sequence-region",
  name_map$new_name,
  1L,
  name_map$sequence_length
)

writeLines(
  c("##gff-version 3", sequence_region_lines),
  con = output_gff_path,
  useBytes = TRUE
)

write.table(
  final_gff %>% select(-parent_gene_id, -feature_row),
  file = output_gff_path,
  append = TRUE,
  sep = "\t",
  col.names = FALSE,
  row.names = FALSE,
  quote = FALSE,
  na = ".",
  fileEncoding = "UTF-8"
)

written_lines <- readLines(output_gff_path, warn = FALSE)
written_body <- written_lines[!str_starts(written_lines, "#") & nzchar(written_lines)]
written_field_counts <- str_count(written_body, fixed("\t")) + 1L

if (any(written_field_counts != 9L)) {
  stop(
    "Output GFF3 contains ", sum(written_field_counts != 9L),
    " row(s) without exactly 9 fields."
  )
}

cat("\nSUCCESS\n")
cat("  FASTA:  ", output_fasta_path, "\n", sep = "")
cat("  GFF3:   ", output_gff_path, "\n", sep = "")
cat("  Review: ", output_xlsx_path, "\n", sep = "")
cat("  N gaps: ", output_gaps_path, "\n", sep = "")
cat("  Gap overlaps: ", output_gap_overlaps_path, "\n", sep = "")
cat("\nFeature counts\n")
print(table(final_gff$type))
cat("\nSuggested table2asn additions: -euk -m Eukaryota -T\n")
cat(
  "  Internal stops: ",
  output_internal_stops_path,
  "\n",
  sep = ""
)
# 
# 
