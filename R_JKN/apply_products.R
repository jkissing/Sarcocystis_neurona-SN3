#!/usr/bin/env Rscript
# apply_products.R: from the curators' TSV to the merged GFF3 (and the protein FASTA).  Base R only.
#
# Usage:
#   Rscript apply_products.R GFF3_IN CURATED_TSV HARMONIZATION_TSV OUTDIR [FASTA_IN [RENAMES_TSV [OVERRIDES_TSV]]]
#
#   GFF3_IN           annotation whose mRNA lines carry product=  (e.g. 261216_mRNA/SN3v2_curated.gff3)
#   CURATED_TSV       the curators' table SN3_Curated_Annotation.tsv; column Final_Call_Manual = product name
#   HARMONIZATION_TSV decisions for names that are the same words written differently (columns variant, chosen)
#   OUTDIR            receives SN3v2_curated.gff3, PRODUCTS_CHANGES.tsv and, if FASTA_IN is given, SN3v2_proteins.faa
#
# What it does
#   1. takes Final_Call_Manual of every protein as the product name;
#   2. harmonizes: a name listed in HARMONIZATION_TSV is replaced by the chosen spelling (rules, in this order:
#      artifact, case, majority of the curators' own choices, then judgement for ties; see HARMONIZATION_TSV);
#   3. writes the name into product= of every mRNA line of the GFF3 (and into the FASTA headers);
#      only that attribute changes, every other line and column is copied unchanged.
# If the TSV holds a spelling variant that the decision table does not cover (for example in a new version from
# the curators), nothing is written: HARMONIZATION_TODO.tsv lists the new groups with a majority proposal.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: Rscript apply_products.R GFF3_IN CURATED_TSV HARMONIZATION_TSV OUTDIR [FASTA_IN [RENAMES_TSV [OVERRIDES_TSV]]]")
gff_in <- args[1]; tsv_in <- args[2]; harm_in <- args[3]; outdir <- args[4]
faa_in <- if (length(args) >= 5) args[5] else NA_character_
ren_in <- if (length(args) >= 6) args[6] else NA_character_
ovr_in <- if (length(args) >= 7) args[7] else NA_character_      # optional: gene-level corrections (locus_tag, expected_current_name, new_name, reason), applied last      # optional: names NCBI would rewrite (accepted), applied after the harmonization
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

key <- function(x) gsub("[^a-z0-9]", "", tolower(x))   # the words only: ignores case, punctuation and spacing
esc <- list(c("%", "%25"), c(",", "%2C"), c(";", "%3B"), c("=", "%3D"), c("&", "%26"), c("\t", "%09"), c("\n", "%0A"), c("\r", "%0D"))
enc <- function(x) { for (p in esc)          x <- gsub(p[1], p[2], x, fixed = TRUE); x }   # GFF3 escaping, % first
dec <- function(x) { for (p in rev(esc))     x <- gsub(p[2], p[1], x, fixed = TRUE); x }   # and back, % last
attr_of <- function(a, k) {                                                               # value of attribute k, NA if absent
  hit <- grepl(paste0("(^|;)", k, "="), a)
  out <- rep(NA_character_, length(a))
  out[hit] <- sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit])
  out
}

## 1. the curators' names -------------------------------------------------------------------------------
cur <- read.delim(tsv_in, quote = "\"", colClasses = "character", na.strings = character(0),
                  check.names = FALSE, comment.char = "")
stopifnot("Final_Call_Manual" %in% names(cur), !anyDuplicated(cur$Protein_ID))
curator <- setNames(cur$Final_Call_Manual, cur$Protein_ID)
stopifnot(all(nzchar(curator)), all(curator == trimws(curator)))

## 2. harmonize ----------------------------------------------------------------------------------------
harm <- read.delim(harm_in, quote = "", colClasses = "character", na.strings = character(0))
stopifnot(all(key(harm$variant) == key(harm$chosen)))          # a decision may only change formatting, never the words
if (length(setdiff(harm$variant, curator))) warning("variants in the decision table that are not in the TSV: ",
                                                    paste(head(setdiff(harm$variant, curator), 3), collapse = " | "))
m <- match(curator, harm$variant)
chosen <- curator
chosen[!is.na(m)] <- harm$chosen[m[!is.na(m)]]
harm_flag <- chosen != curator                                  # genes whose name was harmonized
u <- unique(chosen)
left <- u[key(u) %in% key(u)[duplicated(key(u))]]               # spellings of one name that are still different
if (length(left)) {
  todo <- data.frame(variant = left, n_genes = as.integer(table(chosen)[left]), stringsAsFactors = FALSE)
  prop <- character(nrow(todo))
  for (i in split(seq_len(nrow(todo)), key(todo$variant))) {   # proposal: the majority spelling, blank if tied
    top <- i[todo$n_genes[i] == max(todo$n_genes[i])]
    prop[i] <- if (length(top) == 1) todo$variant[top] else ""
  }
  todo$proposed <- prop
  write.table(todo, file.path(outdir, "HARMONIZATION_TODO.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  stop(length(left), " spellings are not covered by ", harm_in, "; see ", file.path(outdir, "HARMONIZATION_TODO.tsv"),
       ". Add them to the decision table and run again.")
}

## 2b. renames (optional) ------------------------------------------------------------------------------
ren_flag <- setNames(rep(FALSE, length(chosen)), names(chosen))
if (!is.na(ren_in)) {
  ren <- read.delim(ren_in, quote = "", colClasses = "character", na.strings = character(0))
  stopifnot(!anyDuplicated(ren$variant), all(ren$variant != ren$chosen))
  if (length(setdiff(ren$variant, chosen))) stop("renames not in the table: ", paste(head(setdiff(ren$variant, chosen), 3), collapse = " | "))
  m2 <- match(chosen, ren$variant)
  ren_flag[!is.na(m2)] <- TRUE
  chosen[!is.na(m2)] <- ren$chosen[m2[!is.na(m2)]]
}

## 2c. gene-level corrections (optional), last -------------------------------------------------------------
ovr_flag <- setNames(rep(FALSE, length(chosen)), names(chosen))
if (!is.na(ovr_in)) {
  ovr <- read.delim(ovr_in, quote = "", colClasses = "character", na.strings = character(0))
  stopifnot(!anyDuplicated(ovr$locus_tag), all(ovr$locus_tag %in% names(chosen)))
  bad <- ovr$locus_tag[chosen[ovr$locus_tag] != ovr$expected_current_name]
  if (length(bad)) stop("these genes do not have the expected name: ", paste(head(bad, 3), collapse = ", "))
  chosen[ovr$locus_tag] <- ovr$new_name
  ovr_flag[ovr$locus_tag] <- TRUE
}

## 3. the GFF3 -----------------------------------------------------------------------------------------
lines <- readLines(gff_in, warn = FALSE)
feat  <- which(!startsWith(lines, "#") & nzchar(lines))
cols  <- strsplit(lines[feat], "\t", fixed = TRUE)
type  <- vapply(cols, `[`, "", 3)
attr  <- vapply(cols, `[`, "", 9)
isg <- type == "gene"; ism <- type == "mRNA"

gtag <- attr_of(attr[isg], "locus_tag")
gcol <- function(j) vapply(cols[isg], `[`, "", j)
gid  <- setNames(gtag, attr_of(attr[isg], "ID"))
tag  <- unname(gid[attr_of(attr[ism], "Parent")])              # locus tag of every mRNA
old_raw <- attr_of(attr[ism], "product")
stopifnot(!anyNA(tag), !anyDuplicated(tag), !anyNA(old_raw), setequal(tag, names(curator)))
stopifnot(identical(enc(dec(old_raw)), old_raw))                # the escaping reproduces the file as it is now
old <- setNames(dec(old_raw), tag)

# the table and the GFF3 describe the same genes (guards against a shifted column in the TSV)
g <- match(cur$Protein_ID, gtag)
stopifnot(!anyNA(g), all(cur$Sequence_ID == gcol(1)[g], cur$Start == gcol(4)[g], cur$End == gcol(5)[g], cur$Strand == gcol(7)[g]))

new_attr <- mapply(function(a, p) {
  it <- strsplit(a, ";", fixed = TRUE)[[1]]
  k <- startsWith(it, "product=")
  stopifnot(sum(k) == 1)
  it[k] <- paste0("product=", enc(p))
  paste(it, collapse = ";")
}, attr[ism], chosen[tag], USE.NAMES = FALSE)
idx <- which(ism)
for (j in seq_along(idx)) cols[[idx[j]]][9] <- new_attr[j]
lines[feat[idx]] <- vapply(cols[idx], paste, "", collapse = "\t")  # only the mRNA lines are rewritten
writeLines(lines, file.path(outdir, "SN3v2_curated.gff3"), useBytes = TRUE)

## 4. the protein FASTA (optional) ---------------------------------------------------------------------
if (!is.na(faa_in)) {
  fa <- readLines(faa_in, warn = FALSE)
  h <- which(startsWith(fa, ">"))
  ftag <- sub("^>([^ ]+).*", "\\1", fa[h])
  stopifnot(setequal(ftag, tag), !anyDuplicated(ftag), all(sub("^>[^ ]+ ?", "", fa[h]) == unname(old[ftag])))
  fa[h] <- paste0(">", ftag, " ", unname(chosen[ftag]))        # sequence lines are not touched
  writeLines(fa, file.path(outdir, "SN3v2_proteins.faa"), useBytes = TRUE)
}

## 5. what changed -------------------------------------------------------------------------------------
chg <- data.frame(locus_tag = tag, old_product = unname(old[tag]), new_product = unname(chosen[tag]),
                  curator_name = unname(curator[tag]), stringsAsFactors = FALSE)
chg$harmonized <- ifelse(harm_flag[chg$locus_tag], "yes", "")
chg$ncbi_renamed <- ifelse(ren_flag[chg$locus_tag], "yes", "")
chg$gene_override <- ifelse(ovr_flag[chg$locus_tag], "yes", "")
chg <- chg[chg$new_product != chg$old_product, ]
chg <- chg[order(chg$locus_tag, method = "radix"), ]
write.table(chg, file.path(outdir, "PRODUCTS_CHANGES.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("mRNA lines: %d | products changed: %d | of these harmonized: %d, renamed: %d, corrected at gene level: %d | distinct names: %d",
                length(tag), nrow(chg), sum(chg$harmonized == "yes"), sum(chg$ncbi_renamed == "yes"), sum(chg$gene_override == "yes"), length(unique(chosen))))
message("written to ", outdir)
