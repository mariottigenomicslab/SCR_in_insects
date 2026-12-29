#!/usr/bin/env Rscript
# =============================================================================
# Step 3.2  Train the final models on all labelled genes and predict every gene.
#
#   The three models are trained once on all labelled genes that have extension reads (762 genes) and then give
#   a readthrough probability to every quantified gene (unlabelled "prediction" genes + labelled genes).
#
# Reads   config/paths.R inputs: ml_matrix, feature_table, gene_sets, cv_folds (labels and extension-read flags)
# Writes  results/3_readthrough_prediction/final_model/
#           probabilities.tsv   probability per gene and model        models.rds        the fitted models
#           inner_probs.tsv     caret internal-CV probabilities       training_genes.tsv, fit_info.tsv
# Time    ~1 min.   Usage: Rscript --vanilla 3_readthrough_prediction/2_final_model.R
# =============================================================================
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
O <- file.path(RESULTS, "3_readthrough_prediction", "final_model")
if (file.exists(file.path(O, "probabilities.tsv"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

D <- load_inputs()
fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE)
meta <- fo[, c("gene_ID", "y", "cds", "zero")]
stopifnot(!is.null(INPUTS$reference_folds) || nrow(meta) == 963, setequal(meta$gene_ID, D$train_ids))   # 963 = V05 folds
f <- fit_model(D, meta, c(D$pred_ids, meta$gene_ID))

saveRDS(f$mods, file.path(O, "models.rds"))
w(data.frame(gene_ID = rownames(f$probs), f$probs, row.names = NULL), file.path(O, "probabilities.tsv"))
w(data.frame(gene_ID = rownames(f$inner), f$inner, row.names = NULL), file.path(O, "inner_probs.tsv"))
w(data.frame(gene_ID = f$selected, class = meta$y[match(f$selected, meta$gene_ID)], cds_density = D$cds[f$selected],
             zero_ext = D$zero[f$selected]), file.path(O, "training_genes.tsv"))
w(data.frame(strategy = "A1w", n_features = f$n_features, features = paste(f$features, collapse = ","), tunes = f$tunes),
  file.path(O, "fit_info.tsv"))
writeLines(capture.output(sessionInfo()), file.path(O, "sessionInfo.txt"))
log_msg("trained on ", length(f$selected), " genes; prediction genes called by >= 1 model: ",
        sum(rowSums(f$probs[D$pred_ids, ] >= .5) > 0), " -> ", O)
