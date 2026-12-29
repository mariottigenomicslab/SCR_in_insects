#!/usr/bin/env Rscript
# =============================================================================
# Step 3.1  How well do the models work on genes they have not seen?  (5 x 5-fold cross-validation)
#
#   The 963 labelled genes are split into 5 parts ("folds"); the models are trained on 4 parts and tested on the
#   5th, five times, and the whole procedure is repeated 5 times with different splits (25 fits in total).
#   The splits are fixed in the input file cv_folds (balanced for label, extension reads and expression).
#
# Reads   config/paths.R inputs: ml_matrix, feature_table, gene_sets, cv_folds
# Writes  results/3_readthrough_prediction/cross_validation/
#           heldout_probs.tsv.gz   probability of each held-out gene, per repeat, fold and model
#           inner_probs.tsv.gz     caret's internal CV probabilities of the training genes
#           insample_probs.tsv.gz  probabilities of the training genes from their own fit
#           fits.tsv               training-set size and selected tuning of each fit; folds.tsv (copy of the input)
# Time    ~5-10 min on 8 cores.   Usage: Rscript --vanilla 3_readthrough_prediction/1_cross_validation.R [cores]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(parallel) })
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
CORES <- as.integer(commandArgs(TRUE)[1]); if (is.na(CORES)) CORES <- 4L
O <- file.path(RESULTS, "3_readthrough_prediction", "cross_validation")
if (file.exists(file.path(O, "heldout_probs.tsv.gz"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

D <- load_inputs()
fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE)
meta <- fo[, c("gene_ID", "y", "cds", "zero")]
stopifnot(!is.null(INPUTS$reference_folds) || nrow(meta) == 963, setequal(meta$gene_ID, D$train_ids))   # 963 = V05 folds
file.copy(INPUTS$cv_folds, file.path(O, "folds.tsv"))

long <- function(m, key) { d <- data.frame(gene_ID = rownames(m), m, check.names = FALSE, row.names = NULL)
  cbind(key, pivot_longer(d, -gene_ID, names_to = "model", values_to = "prob"), row.names = NULL) }
jobs <- unlist(lapply(1:5, function(rp) lapply(1:5, function(k) list(rep = rp, fold = k))), recursive = FALSE)
log_msg(length(jobs), " fits on ", CORES, " cores")
t0 <- Sys.time()
r <- mclapply(jobs, function(j) tryCatch({
    ho <- fo[[paste0("rep", j$rep)]] == j$fold
    f <- fit_model(D, meta[!ho, ], meta$gene_ID[ho])
    key <- data.frame(rep = j$rep, fold = j$fold)
    sel_y <- meta$y[match(f$selected, meta$gene_ID)]
    list(out = long(f$probs, key), inner = long(f$inner, key), ins = long(f$insample, key),
         info = cbind(key, n_train = length(f$selected), n_pos = sum(sel_y == "YES"), n_features = f$n_features, tunes = f$tunes))
  }, error = function(e) paste("ERROR rep", j$rep, "fold", j$fold, conditionMessage(e))),
  mc.cores = CORES, mc.preschedule = FALSE)
lost <- sum(!vapply(r, is.list, TRUE) & !vapply(r, is.character, TRUE))      # a worker killed by the system returns NULL
if (lost || length(r) != length(jobs)) stop(lost, " of ", length(jobs), " fits were lost (worker stopped, usually too little memory): use fewer cores")
bad <- r[sapply(r, is.character)]; if (length(bad)) stop(paste(unlist(bad), collapse = "\n"))
w(bind_rows(lapply(r, `[[`, "out")), gzfile(file.path(O, "heldout_probs.tsv.gz")))
w(bind_rows(lapply(r, `[[`, "inner")), gzfile(file.path(O, "inner_probs.tsv.gz")))
w(bind_rows(lapply(r, `[[`, "ins")), gzfile(file.path(O, "insample_probs.tsv.gz")))
w(bind_rows(lapply(r, `[[`, "info")), file.path(O, "fits.tsv"))
writeLines(capture.output(sessionInfo()), file.path(O, "sessionInfo.txt"))
log_msg("cross-validation done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min -> ", O)
