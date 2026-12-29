#!/usr/bin/env Rscript
# =============================================================================
# Step 3.0  Build the model inputs: one row of 32 Ribo-seq features per gene, the labelled/prediction gene sets,
#           extension lengths, and the fixed cross-validation splits.
#
#   Genes      one transcript per gene; genes with no footprints in the CDS are removed; genes with an in-frame stop
#              inside the CDS are removed unless they are known readthrough genes; extensions shorter than 15 nt removed.
#   Labels     YES = conserved SCR gene (Jungreis et al.), NO = ultrastop gene (not conserved SCR). Labelled genes
#              without extension reads are kept only for the cross-validation splits (step 3.1 trains on genes WITH
#              extension reads). Three genes are always treated as genes to predict (as in the original code; OQ34).
#   Gini       missing control-region Gini -> highest observed value; empty extension -> highest; extension Gini of 0
#              -> smallest non-zero value (Methods, Suppl. Fig. S3B). The table also stores a depth-adjusted CDS Gini
#              (column gini_main; raw value in gini_main_raw). The final model uses the RAW value (lib_prediction.R).
#   CV splits  963 labelled genes into 5 folds, 5 repeats (seeds 20261203-20261207), balanced for label x extension
#              reads x CDS-density tertile.
#
# Reads   config/paths.R inputs: features_all, features_ultrastop (step 2 output), extension_lengths_gtf,
#         conserved_scr_genes, transcript_gene, genes_stop_in_cds
# Writes  results/3_readthrough_prediction/model_inputs/
#           feature_table.tsv  ml_matrix.rds  gene_sets.tsv  extension_lengths.tsv  cv_folds.tsv
# Time    < 1 min.   Usage: Rscript --vanilla 3_readthrough_prediction/0_build_model_inputs.R
#
# Provenance: behaviour-preserving copy of workflow/scripts/c05_ml_classify.R sections 1-4 with SCR_VARIANT =
#   corrected_marco (corrected extension length S16, zero-extension genes kept, depth-adjusted Gini column) and of the
#   fold construction in workflow/scripts/v04_marco_ml.R (stage cv).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(tibble); library(caret) })
source("config/paths.R")
w <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S "), ..., "\n", sep = "")
O <- file.path(RESULTS, "3_readthrough_prediction", "model_inputs")
if (file.exists(file.path(O, "ml_matrix.rds"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

FORCED_TO_PREDICTION <- c("FBgn0030501", "FBgn0030350", "FBgn0032224")   # hard-coded in the original analysis (OQ34)
FEATURES <- c(
  "mean_coverage_main", "percentage_of_non_zero_bp_main", "gini_main",
  "mean_coverage_second", "percentage_of_non_zero_bp_second", "gini_second",
  "mean_coverage", "percentage_of_non_zero_bp", "gini", "gini_downstream_second_second_ration",
  "minus_one_codon_main", "minus_two_codon_main", "minus_three_codon_main", "minus_four_codon_main",
  "minus_one_codon_second", "minus_two_codon_second", "minus_three_codon_second", "minus_four_codon_second",
  paste0("minus", 12:1, "_second"),
  "gini_second_main_ration", "gini_drop_off_RT_rate")
# region suffixes: _main = coding sequence (CDS); _second = readthrough extension; none = control region after the 2nd stop

# ---- 1. extension lengths (annotated length after trimming + the 6 trimmed nt, once per transcript; S16) -----------
len_gtf <- read.table(INPUTS$extension_lengths_gtf, quote = "\"", comment.char = "", stringsAsFactors = FALSE)
colnames(len_gtf)[16] <- "second_orf_length"; colnames(len_gtf)[13] <- "cds_id"
len_gtf <- len_gtf %>% separate(cds_id, c("transcript_id", "trash1", "trash2"), sep = "_")
ext_len <- len_gtf %>% group_by(transcript_id) %>% summarise(length = sum(second_orf_length) + 6)
w(ext_len, file.path(O, "extension_lengths.tsv"))
conserved_ids <- read.delim(INPUTS$conserved_scr_genes)$primary_old

# ---- 2. per-gene features ------------------------------------------------------------------------------------------
feat <- read.delim(INPUTS$features_all, stringsAsFactors = FALSE)
feat_us <- read.delim(INPUTS$features_ultrastop, stringsAsFactors = FALSE)
feat_us <- feat_us[!(feat_us$SCR_status == "YES"), ]               # ultrastop transcripts that are conserved SCR: not negatives
ultrastop_tids <- unique(feat_us$transcript_id)
feat <- rbind(feat, feat_us)
x <- merge(feat[feat$region == "main_orf", ], feat[feat$region == "second_orf", ], "transcript_id", suffixes = c("_main", "_second"))
x <- merge(x, feat[feat$region == "downstream_second", ], "transcript_id")
x <- x[x$mean_coverage_main != 0, ]
x$zero_ext <- x$mean_coverage_second == 0
x$main_second_ratio <- x$mean_coverage_second / x$mean_coverage_main
x$second_downstream_second_ratio <- x$mean_coverage / x$mean_coverage_second
x <- merge(x, ext_len, "transcript_id")
gene_tab <- read.delim(INPUTS$transcript_gene, header = FALSE); colnames(gene_tab) <- c("transcript_id", "gene_ID", "length_main_orf")
x <- merge(x, gene_tab, "transcript_id")

# Gini imputation
x$gini <- ifelse(is.na(x$gini), max(x[!is.na(x$gini), ]$gini), x$gini)
x$gini_second <- ifelse(is.na(x$gini_second) & x$zero_ext, max(x$gini_second, na.rm = TRUE), x$gini_second)
x$gini_second <- ifelse(x$gini_second == 0, min(x[!(x$gini_second == 0), ]$gini_second), x$gini_second)
# depth-adjusted CDS Gini (stored in gini_main; the raw value is kept in gini_main_raw and is what the final model uses)
fit <- loess(gini_main ~ log10(mean_coverage_main) + log10(length_of_region_main), data = x[!x$zero_ext, ], span = 0.5, degree = 1)
at_median <- data.frame(mean_coverage_main = median(x$mean_coverage_main[!x$zero_ext]), length_of_region_main = x$length_of_region_main)
x$gini_main_raw <- x$gini_main
pr <- predict(fit, x)
if (anyNA(pr)) {   # genes outside the fitted density/length range: evaluate the fit at the nearest edge
  fs <- x[!x$zero_ext, ]; cl <- x
  cl$mean_coverage_main    <- pmin(pmax(cl$mean_coverage_main,    min(fs$mean_coverage_main)),    max(fs$mean_coverage_main))
  cl$length_of_region_main <- pmin(pmax(cl$length_of_region_main, min(fs$length_of_region_main)), max(fs$length_of_region_main))
  pr[is.na(pr)] <- predict(fit, cl[is.na(pr), ])
}
x$gini_main <- x$gini_main - pr + predict(fit, at_median)
stopifnot(all(is.finite(x$gini_main)))
x$gini_downstream_second_second_ration <- x$gini / x$gini_second
x$gini_second_main_ration <- x$gini_second / x$gini_main
x$gini_drop_off_RT_rate <- x$gini_downstream_second_second_ration / x$gini_second_main_ration

# gene filters
stop_in_cds <- read.delim(INPUTS$genes_stop_in_cds, header = FALSE)
colnames(stop_in_cds)[1:4] <- c("transcript.ID", "Gene.ID", "CDS_length", "Stop_position")
x <- x[!(x$gene_ID %in% stop_in_cds$Gene.ID) | (x$gene_ID %in% conserved_ids), ]
x <- x[!duplicated(x$transcript_id), ]
x$SCR_status <- ifelse(x$gene_ID %in% conserved_ids, "YES", "NO")
x <- x[!x$zero_ext | x$transcript_id %in% ultrastop_tids | x$gene_ID %in% conserved_ids, ]   # no reads: training only
w(x, file.path(O, "feature_table.tsv"))
x <- x[x$length >= 15, ]                                          # minimal extension length
x$Jungreis_detected_Ribo_detected <- ifelse(x$gene_ID %in% conserved_ids, "YES", "NO")

# ---- 3. labelled (training) and prediction genes --------------------------------------------------------------------
genes_for_training <- as.character(unique(x[((x$transcript_id %in% ultrastop_tids) | x$Jungreis_detected_Ribo_detected == "YES") &
                                              !(x$gene_ID %in% FORCED_TO_PREDICTION), ]$gene_ID))
genes_to_test <- as.character(na.omit(unique(x[!(x$gene_ID %in% genes_for_training) | x$gene_ID %in% FORCED_TO_PREDICTION, ]$gene_ID)))
all_ids <- c(genes_for_training, genes_to_test)
w(data.frame(gene_ID = all_ids, role = rep(c("training", "prediction"), c(length(genes_for_training), length(genes_to_test))),
             label = ifelse(all_ids %in% conserved_ids, "conserved_SCR",
                            ifelse(all_ids %in% x$gene_ID[x$transcript_id %in% ultrastop_tids], "ultrastop", "unlabelled"))),
  file.path(O, "gene_sets.tsv"))

# ---- 4. feature matrix (NA from noise removal -> 0, as in the Methods) ---------------------------------------------
m <- as.data.frame(x[, c("gene_ID", FEATURES, "Jungreis_detected_Ribo_detected")])
m[is.na(m)] <- 0
rownames(m) <- m$gene_ID; m <- na.omit(m); m <- m[, -1]
dv <- dummyVars(Jungreis_detected_Ribo_detected ~ ., data = m)    # identity here; fixes the column order (as original)
mu <- as_tibble(predict(dv, newdata = m))
mu <- cbind(Jungreis_detected_Ribo_detected = m$Jungreis_detected_Ribo_detected, mu); rownames(mu) <- rownames(m)
stopifnot(ncol(mu) == length(FEATURES) + 1)
saveRDS(mu, file.path(O, "ml_matrix.rds"))                          # full precision (text would round NNET inputs)

# ---- 5. cross-validation splits -------------------------------------------------------------------------------------
ft <- read.delim(file.path(O, "feature_table.tsv")); ft <- ft[!duplicated(ft$gene_ID), ]   # as the original (read back from text)
cds <- setNames(ft$mean_coverage_main, ft$gene_ID); zero <- setNames(ft$zero_ext, ft$gene_ID)
lab_ids <- rownames(mu)[rownames(mu) %in% genes_for_training]
meta <- data.frame(gene_ID = lab_ids, y = as.character(mu[lab_ids, "Jungreis_detected_Ribo_detected"]),
                   cds = unname(cds[lab_ids]), zero = unname(zero[lab_ids]))
if (!is.null(INPUTS$reference_folds)) {
  # V06: reuse the reference fold assignment, restricted to the labelled genes present; CDS density and the
  # no-extension-reads flag are taken from THIS feature table (as workflow/scripts/v05_without_Chen.R).
  fo <- read.delim(INPUTS$reference_folds, stringsAsFactors = FALSE)
  fo <- fo[fo$gene_ID %in% lab_ids, ]; stopifnot(setequal(fo$gene_ID, lab_ids))
  fo$cds <- unname(cds[fo$gene_ID]); fo$zero <- unname(zero[fo$gene_ID])
  w(fo, file.path(O, "cv_folds.tsv")); writeLines(capture.output(sessionInfo()), file.path(O, "sessionInfo.txt"))
  log_msg("genes: ", nrow(mu), " (labelled ", length(genes_for_training), ", to predict ", length(genes_to_test),
          "); reference folds reused for ", nrow(fo), " labelled genes -> ", O)
  quit(save = "no")
}
stopifnot(nrow(meta) == 963, sum(meta$y == "YES") == 375, sum(meta$y == "YES" & meta$zero) == 18)
meta$stratum <- with(meta, ifelse(y == "YES" & zero, "YES_zero",
  paste(y, ifelse(zero, "zero", "reads"), ave(log10(cds), y, zero, FUN = function(v) cut(rank(v, ties.method = "first") / length(v), c(0, 1/3, 2/3, 1), labels = FALSE)), sep = "_")))
folds <- do.call(cbind, lapply(1:5, function(rp) {
  set.seed(20261202 + rp); f <- integer(nrow(meta))
  for (s in sort(unique(meta$stratum))) { i <- which(meta$stratum == s); f[i] <- sample(rep_len(sample(5), length(i))) }
  f }))
colnames(folds) <- paste0("rep", 1:5)
w(cbind(meta, folds), file.path(O, "cv_folds.tsv"))
writeLines(capture.output(sessionInfo()), file.path(O, "sessionInfo.txt"))
log_msg("genes: ", nrow(mu), " (labelled ", length(genes_for_training), ", to predict ", length(genes_to_test), "); -> ", O)
