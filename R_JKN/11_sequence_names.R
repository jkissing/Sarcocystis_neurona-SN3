#!/usr/bin/env Rscript
# 11_sequence_names.R -- do the sequence names of the genome FASTA follow the naming rule of supplementary_material_3.R (Jamie K. Norris, Supplementary_Material_Scripts_JKN/)?  Base R only.
#
# Usage:  Rscript R/11_sequence_names.R SN3v2_genome.fsa [OUT.tsv]
#
# The rule (section 3 of supplementary_material_3.R by Jamie K. Norris, gap_min = 10): a sequence is a SCAFFOLD when it contains at least one run of 10 or more N, otherwise a CONTIG;
# within each class the sequences are sorted by length, longest first, and numbered 001, 002, ...; the name is "SN3v2_" + class + "_" + the three-digit number;
# scaffolds come first in the file, then the contigs.  The script rebuilds the names from the sequences alone and compares them with the names in the file
# (this is the information of the Sequence_names sheet of Supplementary Data File 2: current name, class, length).
# Output (optional): a table with the current name, the class and length found, the name the rule gives, and whether they agree.
# Result for SN3v2_genome.fsa (22 Dec 2026): 245 sequences = 16 scaffolds (001-016) + 229 contigs (001-230, number 090 absent); the class in every name is the class found and the
# numbers rise as length falls; because 090 is absent, the names from contig_091 on are one higher than a fresh run of the rule would give ("PASS with gaps").

args <- commandArgs(TRUE); if (!length(args) %in% 1:2) stop("usage: Rscript 11_sequence_names.R GENOME.fsa [OUT.tsv]")
x <- readLines(args[1], warn = FALSE); h <- which(startsWith(x, ">")); end <- c(h[-1] - 1L, length(x))
name <- sub("^>(\\S+).*", "\\1", x[h])
len <- vapply(seq_along(h), function(k) sum(nchar(x[(h[k] + 1L):end[k]])), numeric(1))
has_gap <- vapply(seq_along(h), function(k) grepl("N{10,}", paste(x[(h[k] + 1L):end[k]], collapse = ""), perl = TRUE), logical(1))   # a run of >= 10 N, also across line breaks
cls <- ifelse(has_gap, "scaffold", "contig")
ord <- order(ifelse(cls == "scaffold", 1L, 2L), -len, name, method = "radix")       # scaffolds first, longest first (ties: by the current name)
idx <- ave(seq_along(ord), cls[ord], FUN = seq_along)                                 # number within the class, in that order
rule <- character(length(name)); rule[ord] <- sprintf("SN3v2_%s_%03d", cls[ord], idx)
res <- data.frame(position = seq_along(name), name = name, class = cls, length = as.integer(len), rule_name = rule, agrees = name == rule)
in_rule_order <- all(ord == seq_along(name))                                           # is the file already in the order of the rule?
cat("sequences:", nrow(res), "| scaffolds:", sum(cls == "scaffold"), "| contigs:", sum(cls == "contig"), "| total length:", format(sum(len), big.mark = ","), "bp\n")
cat("names that agree with the rule:", sum(res$agrees), "of", nrow(res), "| file in the order of the rule:", in_rule_order, "\n")
ties <- sum(duplicated(paste(cls, len))); if (ties) cat("note:", ties, "sequences share class and length with another; their order follows the current name\n")
if (!all(res$agrees)) { cat("names that differ from the rule:\n"); print(head(res[!res$agrees, c("position", "name", "class", "length", "rule_name")], 20), row.names = FALSE) }
# Looser test, which tolerates numbers that were left out after the naming (a sequence removed later): the class in the name is the class found, the numbers increase
# with falling length within each class, and the numbers that are missing are listed.
num <- as.integer(sub("^.*_", "", name)); class_ok <- startsWith(name, paste0("SN3v2_", cls, "_")); order_ok <- TRUE; missing <- list()
for (cl in c("scaffold", "contig")) {
  i <- which(cls == cl); o <- i[order(-len[i], name[i], method = "radix")]; order_ok <- order_ok && !is.unsorted(num[o], strictly = TRUE); missing[[cl]] <- setdiff(seq_len(max(num[i])), num[i])
}
cat("class in the name = class found:", all(class_ok), "| numbers rise as length falls (ties by name):", order_ok, "\n")
for (cl in names(missing)) cat("numbers missing from the", cl, "series (1 to", max(num[cls == cl]), "):", if (length(missing[[cl]])) paste(sprintf("%03d", missing[[cl]]), collapse = ", ") else "none", "\n")
cat("RESULT:", if (all(res$agrees)) "PASS: every name is the one the rule gives" else if (all(class_ok) && order_ok) "PASS with gaps: the names follow the rule, but numbers were left out (listed above), so later names are higher than a fresh run gives" else "CHECK", "\n")
if (length(args) == 2) write.table(res[, c("position", "name", "class", "length", "rule_name", "agrees")], args[2], sep = "\t", quote = FALSE, row.names = FALSE)
