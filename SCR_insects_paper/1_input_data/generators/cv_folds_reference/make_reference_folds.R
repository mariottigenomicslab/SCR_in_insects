#!/usr/bin/env Rscript
# =============================================================================
# Generator of the reference cross-validation folds (shipped as 1_input_data/computed: cv_folds_reference/folds.tsv).
#
# 5-fold cross-validation over the 963 labelled genes, repeated 5 times (seed 20261202 + repeat). The folds are
# stratified by class (conserved SCR / ultrastop) x extension reads (yes/no) x CDS-density tertile within each class,
# so each fold has a similar mix of strongly and weakly expressed genes. The release reuses these folds for every
# analysis (restricted to the labelled genes present), so that analyses can be compared gene by gene.
#
# Provenance: an exact extract of workflow/scripts/v04_marco_ml.R (working project), the input block (lines 31-41)
# and stage "cv" (lines 108-117), without the model fits. Nothing else changed.
# Input   the model-input folder the folds were made from (ml_matrix.rds, gene_sets.tsv, feature_table.tsv):
#         working project results/versions/V04_marco/compute/c05_ml (all alignments, corrected processing).
# Usage   Rscript --vanilla make_reference_folds.R <model_input_dir> <out_folds.tsv>
# =============================================================================
args <- commandArgs(TRUE); stopifnot(length(args) == 2); IN <- args[1]; OUT <- args[2]
stopifnot(!file.exists(OUT))
w <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- v04_marco_ml.R lines 31-41 -----------------------------------------------------------------------------------
mm <- readRDS(file.path(IN, "ml_matrix.rds"))   # full precision (see c05_ml_classify.R, corrected_marco)
gs <- read.delim(file.path(IN, "gene_sets.tsv")); ft <- read.delim(file.path(IN, "feature_table.tsv"))
ft <- ft[!duplicated(ft$gene_ID), ]
cds <- setNames(ft$mean_coverage_main, ft$gene_ID); zero <- setNames(ft$zero_ext, ft$gene_ID)
X <- mm; X$Jungreis_detected_Ribo_detected <- factor(X$Jungreis_detected_Ribo_detected, levels = c("YES", "NO"))
train_ids <- gs$gene_ID[gs$role == "training"]; pred_ids <- gs$gene_ID[gs$role == "prediction"]
lab_all <- X[rownames(X) %in% train_ids, ]                       # 963, matrix order
stopifnot(nrow(lab_all) == 963, sum(lab_all$Jungreis_detected_Ribo_detected == "YES") == 375)
meta <- data.frame(gene_ID = rownames(lab_all), y = as.character(lab_all$Jungreis_detected_Ribo_detected),
                   cds = unname(cds[rownames(lab_all)]), zero = unname(zero[rownames(lab_all)]))
stopifnot(!anyNA(meta$cds), all(meta$cds > 0), sum(meta$y == "YES" & meta$zero) == 18)

# ---- v04_marco_ml.R stage "cv", lines 108-117 (fold assignment only) ----------------------------------------------
NREP <- 5; NFOLD <- 5
meta$stratum <- with(meta, ifelse(y == "YES" & zero, "YES_zero",
  paste(y, ifelse(zero, "zero", "reads"), ave(log10(cds), y, zero, FUN = function(v) cut(rank(v, ties.method = "first") / length(v), c(0, 1/3, 2/3, 1), labels = FALSE)), sep = "_")))
folds <- do.call(cbind, lapply(seq_len(NREP), function(rp) {
  set.seed(20261202 + rp); f <- integer(nrow(meta))
  for (s in sort(unique(meta$stratum))) { i <- which(meta$stratum == s); f[i] <- sample(rep_len(sample(NFOLD), length(i))) }
  f }))
colnames(folds) <- paste0("rep", seq_len(NREP)); fo <- cbind(meta, folds)
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
w(fo, OUT); print(table(fo$stratum, fo$rep1))
