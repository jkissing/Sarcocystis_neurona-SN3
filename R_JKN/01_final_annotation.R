#!/usr/bin/env Rscript
# 01_final_annotation.R -- from the annotation release of 9 December 2026 to the FINAL public annotation (GFF3 + proteins).  Base R only.
#
# Usage:
#   Rscript R/01_final_annotation.R RELEASE_DIR INPUTS_DIR GENOME_FASTA OUTDIR
#     RELEASE_DIR  folder with SN3v2_curated.gff3 and SN3v2_proteins.faa of the release of 9 Dec 2026
#                  (what reproduce.sh of the integration step builds; MD5 01027bd5... and 28c40eb0...)
#     INPUTS_DIR   this repository's inputs/ folder (decision tables and the curators' product table)
#     GENOME_FASTA SN3v2_genome.fsa (used only to check the 28S extension: inside the contig, no N)
#     OUTDIR       result folder
#
# The five steps, in the order that matters (each one is checked before the next starts):
#   1. gene lines   27 gene lines are shortened to the extent of their mRNA (inputs/ADJUSTMENTS.tsv; the old coordinates must match)
#   2. products     product names from the curators' table + decisions (apply_products.R, which sits next to this script)
#   3. locus tags   the locus-tag number of each gene follows the gene order again (3 tags change; TAG_CHANGES.tsv);
#                   gene blocks and protein records are put back in tag order
#   4. 28S rRNA     SN3V2_c072000007 7,916-11,198 -> 7,895-11,441 (inputs/ADJUSTMENTS_28S_rRNA.tsv); partial flags removed
#   5. public file  the old_locus_tag attribute is removed from the gene lines; the version WITH the old tags is kept for our own reference
# Outputs in OUTDIR:  SN3v2_curated.gff3 (public)   SN3v2_proteins.faa   SN3v2_curated_with_old_locus_tags.gff3   TAG_CHANGES.tsv   PRODUCTS_CHANGES.tsv
#                     step1_gene_lines/  step2_products/ (the intermediate files)   MD5 sums are printed at the end.
# Expected MD5 (2026-12-22):  SN3v2_curated.gff3 55a1f81165ff9dad30ace338d712df76   SN3v2_proteins.faa 3975ecdc38db6929c0c2a0ef39bdee3e

args <- commandArgs(TRUE)
if (length(args) != 4) stop("usage: Rscript 01_final_annotation.R RELEASE_DIR INPUTS_DIR GENOME_FASTA OUTDIR")
rel <- args[1]; inp <- args[2]; genome <- args[3]; out <- args[4]
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- helpers
rd <- function(f) readLines(f, warn = FALSE)
wr <- function(x, f) { con <- file(f, "wb"); on.exit(close(con)); writeLines(x, con, sep = "\n", useBytes = TRUE) }
attr_of <- function(a, k) {                                  # value of attribute k (NA when absent), for a vector of column-9 strings
  hit <- grepl(paste0("(^|;)", k, "="), a, useBytes = TRUE)
  o <- rep(NA_character_, length(a)); o[hit] <- sub(paste0(".*(^|;)", k, "=([^;]*).*"), "\\2", a[hit], useBytes = TRUE); o
}
read_gff <- function(f) {                                    # keeps every line; `m` holds the 9 columns of the feature lines
  x <- rd(f); body <- !(startsWith(x, "#") | !nzchar(x))
  sp <- strsplit(x[body], "\t", fixed = TRUE); stopifnot(all(lengths(sp) == 9))
  list(x = x, body = body, m = do.call(rbind, sp))
}
write_gff <- function(g, f) { x <- g$x; x[g$body] <- do.call(paste, c(as.data.frame(g$m, stringsAsFactors = FALSE), sep = "\t")); wr(x, f) }
read_adjust <- function(f) {                                 # rows of an adjustment table: columns 2-8 = gene_id, locus_tag, seqid, old_start, old_end, new_start, new_end
  x <- rd(f); x <- x[nzchar(x) & !startsWith(x, "#") & !startsWith(x, "date\t")]
  do.call(rbind, lapply(strsplit(x, "\t", fixed = TRUE), function(c) { stopifnot(length(c) >= 8); c[2:8] }))
}
TRANSCRIPTS <- c("mRNA", "ncRNA", "tRNA", "rRNA")
md5 <- function(f) unname(tools::md5sum(f))

## ---------------------------------------------------------------- 1. gene lines = extent of their transcript
cat("== 1. gene lines\n")
g <- read_gff(file.path(rel, "SN3v2_curated.gff3"))
cat("release GFF3 MD5:", md5(file.path(rel, "SN3v2_curated.gff3")), "(expected 01027bd50ee79e487d3936e94ccc32a9)\n")
adj <- read_adjust(file.path(inp, "ADJUSTMENTS.tsv"))
id <- attr_of(g$m[, 9], "ID"); par <- attr_of(g$m[, 9], "Parent"); typ <- g$m[, 3]
changed <- 0L
for (r in seq_len(nrow(adj))) {
  i <- which(typ == "gene" & id == adj[r, 1]); stopifnot(length(i) == 1, g$m[i, 1] == adj[r, 3])
  if (g$m[i, 4] == adj[r, 6] && g$m[i, 5] == adj[r, 7]) next                      # already applied
  stopifnot(grepl(paste0("(^|;)locus_tag=", adj[r, 2], "(;|$)"), g$m[i, 9]), g$m[i, 4] == adj[r, 4], g$m[i, 5] == adj[r, 5])
  g$m[i, 4] <- adj[r, 6]; g$m[i, 5] <- adj[r, 7]; changed <- changed + 1L
  k <- which(typ %in% TRANSCRIPTS & par == adj[r, 1])                              # the gene must now equal its transcript
  stopifnot(length(k) == 1, g$m[k, 4] == g$m[i, 4], g$m[k, 5] == g$m[i, 5])
}
cat(changed, "gene lines shortened to their transcript\n")
dir.create(file.path(out, "step1_gene_lines"), showWarnings = FALSE)
write_gff(g, file.path(out, "step1_gene_lines", "SN3v2_curated.gff3"))
cat("step 1 GFF3 MD5:", md5(file.path(out, "step1_gene_lines", "SN3v2_curated.gff3")), "\n")

## ---------------------------------------------------------------- 2. product names (apply_products.R)
cat("== 2. product names\n")
s2 <- file.path(out, "step2_products")
st <- system2("Rscript", c(shQuote(file.path(here, "apply_products.R")), shQuote(file.path(out, "step1_gene_lines", "SN3v2_curated.gff3")),
                           shQuote(file.path(inp, "SN3_Curated_Annotation.tsv")), shQuote(file.path(inp, "HARMONIZATION.tsv")), shQuote(s2),
                           shQuote(file.path(rel, "SN3v2_proteins.faa")), shQuote(file.path(inp, "NCBI_RENAMES.tsv")), shQuote(file.path(inp, "NAME_OVERRIDES.tsv"))))
stopifnot(identical(st, 0L))

## ---------------------------------------------------------------- 3. locus tags follow the gene order again
cat("== 3. locus tags\n")
g <- read_gff(file.path(s2, "SN3v2_curated.gff3"))
x <- g$x; ty <- rep(NA_character_, length(x)); ty[g$body] <- g$m[, 3]
bid <- cumsum(!is.na(ty) & ty == "gene")                                       # block number of every line (0 = header lines before the first gene)
gi <- which(!is.na(ty) & ty == "gene"); ng <- length(gi); stopifnot(ng == 8104)
gm <- g$m[match(gi, which(g$body)), , drop = FALSE]
tx_of_block <- tapply(ifelse(!is.na(ty) & ty %in% TRANSCRIPTS, ty, NA_character_)[bid > 0], bid[bid > 0], function(v) v[!is.na(v)])
stopifnot(all(lengths(tx_of_block) == 1))
genes <- data.frame(i = seq_len(ng), seq = gm[, 1], s = as.integer(gm[, 4]), e = as.integer(gm[, 5]), tag = attr_of(gm[, 9], "locus_tag"),
                    id = attr_of(gm[, 9], "ID"), type = unlist(tx_of_block, use.names = FALSE), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(genes$tag))
DIG <- list(mRNA = 0L, ncRNA = c(3L, 7L), tRNA = 5L, rRNA = c(3L, 5L, 7L))      # last digit of the gene number by feature type
new_tag <- character(ng)
for (sq in unique(genes$seq)) {                                                  # per sequence: ordered by start, end, file position
  ix <- which(genes$seq == sq); ix <- ix[order(genes$s[ix], genes$e[ix], ix)]; prev <- 0L
  for (k in ix) {
    n <- prev + 1L; while (!((n %% 10L) %in% DIG[[genes$type[k]]])) n <- n + 1L
    new_tag[k] <- sprintf("SN3V2_%s%s%06d", substr(genes$tag[k], 7, 7), substr(genes$tag[k], 8, 10), n); prev <- n
  }
}
ch <- which(new_tag != genes$tag); cat("genes whose tag the numbering scheme changes:", length(ch), "\n")
faa <- rd(file.path(s2, "SN3v2_proteins.faa"))
if (length(ch)) {
  stopifnot(!anyDuplicated(new_tag), all(substr(new_tag[ch], 1, 10) == substr(genes$tag[ch], 1, 10)))
  M <- setNames(new_tag[ch], genes$tag[ch])
  rank <- match(genes$seq, unique(genes$seq)); num <- as.integer(substr(new_tag, nchar(new_tag) - 5, nchar(new_tag)))
  keyed <- order(rank, num)                                                      # canonical order of the gene blocks
  blocks <- split(x[bid > 0], bid[bid > 0])
  for (k in ch) {                                                                # the gene line of a changed gene gets its new tag
    b <- blocks[[as.character(k)]]; f <- strsplit(b[1], "\t", fixed = TRUE)[[1]]; a <- strsplit(f[9], ";", fixed = TRUE)[[1]]
    a[a == paste0("locus_tag=", genes$tag[k])] <- paste0("locus_tag=", new_tag[k]); f[9] <- paste(a, collapse = ";"); blocks[[as.character(k)]][1] <- paste(f, collapse = "\t")
  }
  x <- c(x[bid == 0], unlist(blocks[as.character(keyed)], use.names = FALSE))
  pos_of_new <- setNames(match(seq_len(ng), keyed), new_tag)                      # new tag -> position in the canonical order
  grp <- cumsum(startsWith(faa, ">")); recs <- split(faa, grp)
  tag <- vapply(recs, function(r) sub("^>(\\S+).*", "\\1", r[1]), ""); stopifnot(all(tag %in% genes$tag))
  newt <- unname(ifelse(tag %in% names(M), M[tag], tag))
  recs <- mapply(function(r, t, n) { if (t != n) r[1] <- paste0(">", n, substring(r[1], nchar(t) + 2)); r }, recs, tag, newt, SIMPLIFY = FALSE)
  faa <- unlist(recs[order(pos_of_new[newt])], use.names = FALSE)
  rows <- character()                                                            # the change log
  for (k in ch[order(genes$tag[ch])]) {
    o <- genes$tag[k]; n <- new_tag[k]
    why <- if (n %in% genes$tag && !is.na(M[n]) && M[n] == o)
      paste0("tag exchanged with the gene that had ", n, " in the release: the gene lines were shortened on 2026-12-15 (ADJUSTMENTS.tsv), so the order of the two genes by start is now the reverse of the order of their numbers")
    else { later <- sort(unlist(lapply(which(genes$seq == genes$seq[k]), function(j) { t <- if (genes$tag[j] %in% names(M)) M[[genes$tag[j]]] else genes$tag[j]; if (t > n) t })), method = "radix")
           paste0("renumbered to follow the numbering scheme: a gene line was shortened on 2026-12-15 (ADJUSTMENTS.tsv) so that this gene now starts before ", if (length(later)) later[1] else "the next gene") }
    rows <- c(rows, paste(c(o, n, genes$id[k], genes$type[k], genes$seq[k], genes$s[k], genes$e[k], why), collapse = "\t"))
  }
  wr(c("old_locus_tag_release_2026-12-09\tnew_locus_tag\tgene_id\ttype\tsequence\tgene_start\tgene_end\treason", rows), file.path(out, "TAG_CHANGES.tsv"))
  for (k in ch) cat("  ", genes$tag[k], "->", new_tag[k], "(", genes$type[k], ")\n")
}
tmp <- file.path(out, "step3_tags.gff3"); wr(x, tmp); g <- read_gff(tmp); invisible(file.remove(tmp))   # parse again after the re-ordering

pc <- rd(file.path(s2, "PRODUCTS_CHANGES.tsv"))                                  # the product change log follows the new tags (first column), sorted by tag
if (length(ch)) { tg <- sub("\t.*$", "", pc[-1]); nt <- unname(ifelse(tg %in% names(M), M[tg], tg)); pc <- c(pc[1], paste0(nt, substring(pc[-1], nchar(tg) + 1))[order(nt, method = "radix")]) }
wr(pc, file.path(out, "PRODUCTS_CHANGES.tsv"))

## ---------------------------------------------------------------- 4. 28S rRNA extension
cat("== 4. 28S rRNA\n")
adj28 <- read_adjust(file.path(inp, "ADJUSTMENTS_28S_rRNA.tsv")); stopifnot(nrow(adj28) == 1)
id <- attr_of(g$m[, 9], "ID"); par <- attr_of(g$m[, 9], "Parent"); typ <- g$m[, 3]
gl <- which(typ == "gene" & id == adj28[1, 1]); stopifnot(length(gl) == 1, g$m[gl, 1] == adj28[1, 3], grepl(paste0("(^|;)locus_tag=", adj28[1, 2], "(;|$)"), g$m[gl, 9]))
rl <- which(par == adj28[1, 1]); stopifnot(length(rl) == 1, typ[rl] == "rRNA")
el <- which(par == id[rl]); stopifnot(length(el) >= 1, all(typ[el] == "exon"))
lines28 <- c(gl, rl, el)
if (all(g$m[lines28, 4] == adj28[1, 6] & g$m[lines28, 5] == adj28[1, 7])) { cat("already extended\n") } else {
  stopifnot(all(g$m[lines28, 4] == adj28[1, 4] & g$m[lines28, 5] == adj28[1, 5]))
  ns <- as.integer(adj28[1, 6]); ne <- as.integer(adj28[1, 7]); ctg <- adj28[1, 3]
  gx <- rd(genome); h <- which(startsWith(gx, ">")); nm <- sub("^>(\\S+).*", "\\1", gx[h]); end <- c(h[-1] - 1L, length(gx)); j <- match(ctg, nm); stopifnot(!is.na(j))
  sq <- toupper(paste(gx[(h[j] + 1L):end[j]], collapse = "")); rm(gx)
  stopifnot(ns >= 1, ne <= nchar(sq), !grepl("N", substr(sq, ns, ne), fixed = TRUE))                               # inside the contig, no N
  oth <- which(typ == "gene" & g$m[, 1] == ctg & seq_along(typ) != gl)                                                # no overlap with another gene
  stopifnot(!any(as.integer(g$m[oth, 4]) <= ne & as.integer(g$m[oth, 5]) >= ns))
  g$m[lines28, 4] <- adj28[1, 6]; g$m[lines28, 5] <- adj28[1, 7]
  for (l in lines28) g$m[l, 9] <- paste(Filter(function(a) !grepl("^(start_range|end_range)=", a), strsplit(g$m[l, 9], ";", fixed = TRUE)[[1]]), collapse = ";")
  cat("28S", adj28[1, 4], "-", adj28[1, 5], "->", ns, "-", ne, "; partial flags removed on", length(lines28), "lines\n")
}
with_old <- file.path(out, "SN3v2_curated_with_old_locus_tags.gff3"); write_gff(g, with_old)

## ---------------------------------------------------------------- 5. public GFF3 (no old_locus_tag) and the protein FASTA
cat("== 5. public files\n")
x <- rd(with_old); n_old <- sum(grepl(";old_locus_tag=", x, fixed = TRUE, useBytes = TRUE))
pub <- ifelse(startsWith(x, "#"), x, sub(";old_locus_tag=[^;\t]*", "", x, useBytes = TRUE)); stopifnot(!any(grepl("old_locus_tag", pub, fixed = TRUE)), length(pub) == length(x))
wr(pub, file.path(out, "SN3v2_curated.gff3")); wr(faa, file.path(out, "SN3v2_proteins.faa"))
cat("old_locus_tag removed from", n_old, "gene lines\n")
fin <- read_gff(file.path(out, "SN3v2_curated.gff3")); tt <- table(fin$m[, 3])
cat("features:", paste(names(tt), tt, collapse = ", "), "\n")
cat("MD5 SN3v2_curated.gff3  ", md5(file.path(out, "SN3v2_curated.gff3")), "\nMD5 SN3v2_proteins.faa  ", md5(file.path(out, "SN3v2_proteins.faa")),
    "\nMD5 with old locus tags ", md5(with_old), "\n")
