#!/usr/bin/env Rscript
# Step 5.1 - screen and luciferase input tables from the static files in 1_input_data/metadata/.
# T9 derived columns are recomputed from the raw counts (formulas confirmed to reproduce the published columns):
#   norm_<sample>     = counts per million of that sample's total over all inserts in the table
#   reads_allbin_rep  = sum of the four sorted fractions of the replicate
#   logFC_<f>_rep     = log2((CPM of fraction f + 1) / (CPM of unsorted cells of the same replicate + 1))
#                       (plasmid: the same plasmid library against each unsorted replicate)
# Usage (from SCR_insects_paper/): Rscript --vanilla 5_experiments/1_build_screen_inputs.R <metadata_dir> <data_dir>
# Output: <data_dir>/T9_counts.tsv.gz (T9 without statistics), T7_hits.tsv, T12_luciferase.tsv
args <- commandArgs(trailingOnly = TRUE); if (length(args) != 2) stop("usage: 1_build_screen_inputs.R <metadata_dir> <data_dir>")
M <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
rd <- function(f, ...) read.delim(file.path(M, f), check.names = FALSE, quote = "", na.strings = c("", "NA"),
                                  comment.char = "", colClasses = "character", ...)
num <- function(df, text) { for (v in setdiff(names(df), text)) {
    x <- suppressWarnings(as.numeric(df[[v]])); if (all(is.na(x) == is.na(df[[v]]))) df[[v]] <- x }; df }

T9 <- num(rd("T9_inputs.tsv.gz"), c("nt_seq", "aa_seq", "original_sequence", "structure_prediction", "nt_seq_id"))
samples <- c("ultralow01", "Low01", "Medium01", "high01", "ultralow02", "Low02", "Medium02", "high02",
             "Unsorted01", "Unsorted02", "plasmid")
cpm <- setNames(lapply(samples, function(s) 1e6 * T9[[s]] / sum(T9[[s]])), samples)
nm  <- paste0("norm_", samples); nm[samples == "high02"] <- "norm_high2"      # column name as published
derived <- setNames(cpm, nm)
derived$nt_seq_id <- T9$nt_seq_id
for (r in 1:2) derived[[paste0("reads_allbin_rep", r)]] <- rowSums(T9[paste0(c("ultralow0", "Low0", "Medium0", "high0"), r)])
for (f in c("medium", "low", "ultralow", "high", "plasmid")) for (r in 1:2) {
  s <- if (f == "plasmid") "plasmid" else paste0(c(medium = "Medium0", low = "Low0", ultralow = "ultralow0", high = "high0")[[f]], r)
  derived[[sprintf("logFC_%s_rep%d", f, r)]] <- log2((cpm[[s]] + 1) / (cpm[[paste0("Unsorted0", r)]] + 1))
}
T9 <- cbind(T9[, setdiff(names(T9), "nt_seq_id")], as.data.frame(derived, check.names = FALSE))
wt <- function(x, f) { con <- if (grepl("gz$", f)) gzfile(file.path(out, f), "w") else file(file.path(out, f), "w")
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con) }
wt(T9, "T9_counts.tsv.gz")
wt(rd("T7_curation.tsv"), "T7_hits.tsv")
x <- read.delim(file.path(M, "T12.tsv"), quote = "", colClasses = "character")
wt(num(x, c("symbol", "stop_codon", "ATG_mutated", "cells")), "T12_luciferase.tsv")
cat(sprintf("T9 %d inserts, %d columns; T12 %d readings\n", nrow(T9), ncol(T9), nrow(x)))
