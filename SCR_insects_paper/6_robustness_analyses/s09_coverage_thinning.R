#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S9 and the detection-limit table, parts 1 and 4: how low can ribosome-footprint coverage go before
# readthrough and ultrastop genes can no longer be told apart? (Basis of the canonical-CDS density cut-off >= 1e-3.)
#
# Design
#   Genes     V06 labelled training genes WITH extension reads (= the training population) and canonical-CDS density
#             >= 3.7e-3 (highest coverage interval of the held-out performance tables): "well covered".
#   Thinning  each read kept with probability 1/f, f = 1, 2, 5, 10, 20, 50, 100 (3 random repeats for f > 1),
#             per nucleotide and library, on the 67 V06 P-site libraries (uniquely mapped reads);
#             s09_thin_counts.py, then 2_riboseq_processing/4_aggregate_features.py with the unique library sizes (as step 2).
#   Features  built as 3_readthrough_prediction/0_build_model_inputs.R + lib_prediction.R (RAW CDS Gini):
#             Gini imputation constants are those of the real V06 data.
#   Models    the paper's classifiers (GBM, LR, NNET; lib_prediction.R fit_model) refitted on the V06 5-fold split of repeat 1
#             (model_inputs/cv_folds.tsv). Each thinned copy is scored by the fold model that
#             never saw its gene. Call = probability >= 0.5.
#   Classifiable copy = non-zero canonical-CDS AND extension coverage (as for V06 candidates); others get no call.
# Guards (stop on failure)
#   G1 refitted held-out probabilities = saved V06 held-out probabilities (cross_validation/heldout_probs, rep 1), < 1e-12.
#   G2 factor-1 copies reproduce the real V06 model features (max abs difference < 1e-9).
#   G3 factor-1 copies' probabilities = the real genes' held-out probabilities.
#
# Usage (from SCR_insects_paper/, normally through s09_coverage_thinning.sh; needs steps 2 and 3):
#   Rscript --vanilla 6_robustness_analyses/s09_coverage_thinning.R select   <out>          -> selected_genes.tsv, transcripts_*.txt
#   Rscript --vanilla 6_robustness_analyses/s09_coverage_thinning.R evaluate <out> [cores]  -> detection_limit_summary.tsv, ...
# =============================================================================
a <- commandArgs(TRUE); STAGE <- a[1]; CORES <- if (length(a) > 2) as.integer(a[3]) else 3L
stopifnot(length(a) >= 2, STAGE %in% c("select", "evaluate"))
OUT <- a[2]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MIN_CDS_WELL <- 3.7e-3
FACTORS <- c(1, 2, 5, 10, 20, 50, 100)
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")   # MODELS, w, log_msg, load_inputs, fit_model, prob_yes
auc <- function(truth, p) { n1 <- sum(truth); n0 <- sum(!truth); if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0) }                      # Mann-Whitney AUC
D <- load_inputs()
fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE)
stopifnot(setequal(fo$gene_ID, D$train_ids))

if (STAGE == "select") {
  s <- fo[!fo$zero & fo$cds >= MIN_CDS_WELL, c("gene_ID", "y", "cds", "rep1")]
  s$transcript_id <- D$ft$transcript_id[match(s$gene_ID, D$ft$gene_ID)]; stopifnot(!anyNA(s$transcript_id))
  ta <- read.delim(file.path(dirname(INPUTS$features_all), "transcripts.tsv"))$transcript_id
  tu <- read.delim(file.path(dirname(INPUTS$features_ultrastop), "transcripts.tsv"))$transcript_id
  s$c03_set <- ifelse(s$y == "YES", "all", "ultrastop")
  stopifnot(all(s$transcript_id[s$c03_set == "all"] %in% ta), all(s$transcript_id[s$c03_set == "ultrastop"] %in% tu))
  w(s, file.path(OUT, "selected_genes.tsv"))
  writeLines(s$transcript_id[s$c03_set == "all"], file.path(OUT, "transcripts_all.txt"))
  writeLines(s$transcript_id[s$c03_set == "ultrastop"], file.path(OUT, "transcripts_ultrastop.txt"))
  log_msg("selected ", nrow(s), " genes (SCR ", sum(s$y == "YES"), ", ultrastop ", sum(s$y == "NO"), "); CDS >= ", MIN_CDS_WELL)
}

if (STAGE == "evaluate") {
  suppressPackageStartupMessages(library(parallel))
  sel <- read.delim(file.path(OUT, "selected_genes.tsv"), stringsAsFactors = FALSE)
  # -- Gini imputation constants of the real V06 data (as 0_build_model_inputs.R) --------
  rd <- function(f) read.delim(f, stringsAsFactors = FALSE)
  m3 <- function(f) { x <- merge(f[f$region == "main_orf", ], f[f$region == "second_orf", ], "transcript_id", suffixes = c("_main", "_second"))
                      merge(x, f[f$region == "downstream_second", ], "transcript_id") }
  rf <- m3(rbind(rd(INPUTS$features_all), subset(rd(INPUTS$features_ultrastop), SCR_status != "YES")))
  rf <- rf[rf$mean_coverage_main != 0, ]; rf$zero_ext <- rf$mean_coverage_second == 0
  rf <- merge(rf, rd(INPUTS$extension_lengths), "transcript_id")
  gt <- read.delim(INPUTS$transcript_gene, header = FALSE); names(gt) <- c("transcript_id", "gene_ID", "length_main_orf")
  rf <- merge(rf, gt, "transcript_id")
  GINI_MAX <- max(rf$gini, na.rm = TRUE)
  rf$gini_second <- ifelse(is.na(rf$gini_second) & rf$zero_ext, max(rf$gini_second, na.rm = TRUE), rf$gini_second)
  G2_MIN <- min(rf$gini_second[rf$gini_second != 0], na.rm = TRUE)

  # -- thinned copies -> classifier feature matrix ----------------------------------------------------------------------
  x <- m3(rbind(rd(file.path(OUT, "c03/all/features.tsv")), rd(file.path(OUT, "c03/ultrastop/features.tsv"))))
  x$source <- sub("__f.*", "", x$transcript_id)
  x$factor <- as.integer(sub(".*__f(\\d+)_r.*", "\\1", x$transcript_id)); x$rep <- as.integer(sub(".*_r", "", x$transcript_id))
  x$gene_ID <- sel$gene_ID[match(x$source, sel$transcript_id)]; stopifnot(!anyNA(x$gene_ID))
  x$label <- sel$y[match(x$gene_ID, sel$gene_ID)]; x$fold <- sel$rep1[match(x$gene_ID, sel$gene_ID)]
  stopifnot(nrow(x) == nrow(sel) * (1 + 3 * (length(FACTORS) - 1)))
  x$callable <- x$mean_coverage_main != 0 & x$mean_coverage_second != 0
  x$gini <- ifelse(is.na(x$gini), GINI_MAX, x$gini)
  x$gini_second <- ifelse(!is.na(x$gini_second) & x$gini_second == 0, G2_MIN, x$gini_second)
  x$gini_downstream_second_second_ration <- x$gini / x$gini_second
  x$gini_second_main_ration <- x$gini_second / x$gini_main            # classifier: RAW CDS Gini (as lib_prediction.R)
  x$gini_drop_off_RT_rate <- x$gini_downstream_second_second_ration / x$gini_second_main_ration
  FEATS <- setdiff(names(D$X), LABEL)
  stopifnot(all(FEATS %in% names(x)))
  for (f in FEATS) x[[f]][is.na(x[[f]])] <- 0                          # remaining NAs -> 0 (Methods)

  # G2: factor-1 copies = real V06 features
  x1 <- x[x$factor == 1, ]; R <- D$X[x1$gene_ID, FEATS]
  g2 <- max(abs(as.matrix(x1[, FEATS]) - as.matrix(R)))
  log_msg("G2 factor-1 features vs real V06 features: max |diff| = ", signif(g2, 3)); stopifnot(g2 < 1e-9)

  # -- classifier refit per fold (repeat 1) and scoring ----------------------------------------------------------------
  meta <- fo[, c("gene_ID", "y", "cds", "zero")]
  saved <- subset(read.delim(gzfile(file.path(RESULTS, "3_readthrough_prediction/cross_validation/heldout_probs.tsv.gz"))), rep == 1)
  t0 <- Sys.time()
  res <- mclapply(1:5, function(k) {
    ho <- fo$rep1 == k
    f <- fit_model(D, meta[!ho, ], meta$gene_ID[ho])
    xk <- x[x$fold == k & x$callable, ]
    p <- if (nrow(xk)) prob_yes(f$mods, xk[, f$features]) else NULL
    list(k = k, ho = f$probs, p = data.frame(transcript_id = xk$transcript_id, p, check.names = FALSE), tunes = f$tunes)
  }, mc.cores = min(CORES, 5), mc.preschedule = FALSE)
  bad <- sapply(res, inherits, "try-error"); if (any(bad)) stop(res[[which(bad)[1]]])
  log_msg("5 classifier fold fits in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")

  # G1: refit reproduces V06's saved held-out probabilities
  ho <- do.call(rbind, lapply(res, function(r) data.frame(fold = r$k, gene_ID = rownames(r$ho), r$ho, check.names = FALSE)))
  hl <- do.call(rbind, lapply(MODELS, function(m) data.frame(fold = ho$fold, gene_ID = ho$gene_ID, model = m, prob = ho[[m]])))
  g <- merge(hl, saved, by = c("fold", "gene_ID", "model")); stopifnot(nrow(g) == nrow(hl), nrow(g) == nrow(saved))
  g1 <- max(abs(g$prob.x - g$prob.y))
  log_msg("G1 refit vs saved V06 held-out probabilities (rep 1): max |diff| = ", signif(g1, 3)); stopifnot(g1 < 1e-12)

  pr <- do.call(rbind, lapply(res, `[[`, "p"))
  x <- merge(x[, c("transcript_id", "gene_ID", "label", "fold", "factor", "rep", "callable", "mean_coverage_main", "mean_coverage_second")],
             pr, "transcript_id", all.x = TRUE)
  stopifnot(sum(!is.na(x$GBM)) == sum(x$callable))
  # G3: factor-1 copies score exactly as the real genes
  h1 <- x[x$factor == 1, ]; hh <- ho[match(h1$gene_ID, ho$gene_ID), MODELS]
  g3 <- max(abs(as.matrix(h1[, MODELS]) - as.matrix(hh)))
  log_msg("G3 factor-1 probabilities vs real held-out: max |diff| = ", signif(g3, 3)); stopifnot(g3 < 1e-9)

  # -- summary per factor x model ---------------------------------------------------------------------------------
  pos <- x$label == "YES"
  summ <- do.call(rbind, lapply(FACTORS, function(fc) do.call(rbind, lapply(MODELS, function(m) {
    s <- x$factor == fc; cl <- s & x$callable; call <- !is.na(x[[m]]) & x[[m]] >= 0.5
    reps <- sort(unique(x$rep[s]))
    ar <- sapply(reps, function(r) { i <- cl & x$rep == r; auc(pos[i], x[[m]][i]) })
    data.frame(factor = fc, pct_reads_kept = 100 / fc, model = m, copies = sum(s), n_pos = sum(s & pos), n_neg = sum(s & !pos),
               pct_classifiable = round(100 * mean(x$callable[s]), 1),
               pct_pos_classifiable = round(100 * mean(x$callable[s & pos]), 1), pct_neg_classifiable = round(100 * mean(x$callable[s & !pos]), 1),
               median_cds_density_classifiable = signif(median(x$mean_coverage_main[cl]), 2),
               median_cds_density_all = signif(median(x$mean_coverage_main[s]), 2),
               auc = round(auc(pos[cl], x[[m]][cl]), 3), auc_rep_min = round(min(ar), 3), auc_rep_max = round(max(ar), 3),
               sensitivity = round(100 * mean(call[cl & pos]), 1), specificity = round(100 * mean(!call[cl & !pos]), 1),
               pos_called_of_all = round(100 * mean(call[s & pos]), 1), neg_called_of_all = round(100 * mean(call[s & !pos]), 1))
  }))))
  w(summ, file.path(OUT, "detection_limit_summary.tsv"))
  w(x, gzfile(file.path(OUT, "thinned_predictions.tsv.gz")))
  w(data.frame(guard = c("G1_refit_vs_saved_heldout", "G2_factor1_features", "G3_factor1_probabilities"), max_abs_diff = c(g1, g2, g3),
               tunes = c(paste(sapply(res, `[[`, "tunes"), collapse = " || "), "", "")), file.path(OUT, "guards.tsv"))
  writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_evaluate.txt"))
  print(summ[, c("factor", "model", "pct_classifiable", "median_cds_density_classifiable", "auc", "sensitivity", "specificity")], row.names = FALSE)
}
