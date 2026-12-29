#!/usr/bin/env Rscript
# Suppl. Fig. S3B, model step (sensitivity analysis, not a production model): the final fit of step 3.2 repeated with
# two imputation indicators, one-hot coded (36 features). Same training genes, weights and seeds.
#   gini_was_imputed         control-region Gini equals the imputation constant (maximum Gini)
#   gini_second_was_imputed  extension Gini equals the imputation constant (minimum non-zero Gini)
# Port of workflow/scripts/s3b_imputation_sensitivity.R (stage deploy). Usage: Rscript --vanilla <this> <out_dir>
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
O <- commandArgs(TRUE)[1]; stopifnot(!is.na(O))
if (file.exists(file.path(O, "models.rds"))) stop("STOP: exists, refusing to overwrite: ", O)
dir.create(O, recursive = TRUE, showWarnings = FALSE)
D <- load_inputs()
ft <- read.delim(INPUTS$feature_table)
gmax <- max(ft$gini, na.rm = TRUE); g2min <- min(ft$gini_second[ft$gini_second > 0], na.rm = TRUE)
lab <- D$X[[LABEL]]; X <- D$X[, names(D$X) != LABEL]
f1 <- abs(X$gini - gmax) < 1e-12; f2 <- abs(X$gini_second - g2min) < 1e-12
X$gini_was_imputedTRUE <- as.numeric(f1); X$gini_second_was_imputedTRUE <- as.numeric(f2)
X$gini_was_imputedFALSE <- 1 - as.numeric(f1); X$gini_second_was_imputedFALSE <- 1 - as.numeric(f2)
X[[LABEL]] <- lab; D$X <- X
fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE)
meta <- fo[, c("gene_ID", "y", "cds", "zero")]
f <- fit_model(D, meta, meta$gene_ID)
saveRDS(f$mods, file.path(O, "models.rds"))
writeLines(capture.output(sessionInfo()), file.path(O, "sessionInfo.txt"))
log_msg("S3B models: ", length(f$selected), " genes, ", f$n_features, " features -> ", O)
