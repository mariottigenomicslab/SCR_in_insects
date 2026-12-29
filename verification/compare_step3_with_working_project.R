#!/usr/bin/env Rscript
# Release verification (not shipped): do the release step-3 outputs equal the working project's V05 / FSC A1w files?
# Usage (from release/SCR_insects_paper): Rscript --vanilla ../verification/compare_step3_with_working_project.R <results_dir> [V05|V06]
#   V06 (2026-12-04): references = results/versions/V06_unique_without_Chen (tables + compute/v05_refit) and the V06 model
#   inputs in results/versions/V04_marco/compute_NH1_without_Chen/c05_ml; no FSC T02/T03 rows exist for V06 (skipped).
suppressPackageStartupMessages(library(dplyr))
R <- file.path(commandArgs(TRUE)[1], "3_readthrough_prediction"); WP <- "../.."
AN <- commandArgs(TRUE)[2]; if (is.na(AN)) AN <- "V05"
F <- file.path(WP, "results/comparisons/final_strategy_comparison"); V <- file.path(WP, "results/versions/V05_simplified_essential/tables")
SFX <- ""; FOLDREF <- file.path(WP, "results/versions/V04_marco/validation/cv5x5/folds.tsv"); T3UNF <- file.path(F, "production/A1w/scored_candidates_T3.tsv")
if (AN == "V06") { R6 <- file.path(WP, "results/versions/V06_unique_without_Chen"); F <- file.path(R6, "compute/v05_refit/fsc")
  V <- file.path(R6, "tables"); SFX <- "_A1w"; FOLDREF <- file.path(R6, "compute/v05_refit/folds.tsv")
  T3UNF <- file.path(R6, "compute/v05_refit/score/production/A1w/scored_candidates_T3.tsv") }
rd <- function(f) { if (grepl("\\.gz$", f)) read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE) else read.delim(f, check.names = FALSE, stringsAsFactors = FALSE) }
cmp <- function(name, new, old, keys) {
  if ("strategy" %in% names(old) && !"strategy" %in% names(new)) old <- old[old$strategy == "A1w", setdiff(names(old), "strategy")]
  extra <- setdiff(union(names(new), names(old)), intersect(names(new), names(old)))
  new <- new[, intersect(names(new), names(old)), drop = FALSE]; old <- old[, names(new), drop = FALSE]
  o1 <- do.call(order, unname(as.list(new[keys]))); o2 <- do.call(order, unname(as.list(old[keys])))
  new <- new[o1, , drop = FALSE]; old <- old[o2, , drop = FALSE]; rownames(new) <- rownames(old) <- NULL
  if (nrow(new) != nrow(old)) return(data.frame(table = name, rows_new = nrow(new), rows_old = nrow(old), verdict = "DIFFERENT ROW COUNT", max_abs_diff = NA, columns_differing = "", columns_only_in_one = paste(extra, collapse = ",")))
  num <- sapply(new, is.numeric) & sapply(old, is.numeric)
  md <- if (any(num)) max(sapply(names(new)[num], function(c) max(abs(new[[c]] - old[[c]]), 0, na.rm = TRUE))) else 0
  diffc <- names(new)[sapply(names(new), function(c) !identical(if (num[c]) new[[c]] else as.character(new[[c]]), if (num[c]) old[[c]] else as.character(old[[c]])))]
  data.frame(table = name, rows_new = nrow(new), rows_old = nrow(old),
             verdict = if (!length(diffc)) "IDENTICAL" else if (md < 1e-12 && all(num[diffc])) "EQUAL (<1e-12)" else "DIFFERENT",
             max_abs_diff = signif(md, 3), columns_differing = paste(diffc, collapse = ","), columns_only_in_one = paste(extra, collapse = ","))
}
K3 <- c("rep", "fold", "gene_ID", "model")
V4 <- file.path(WP, if (AN == "V06") "results/versions/V04_marco/compute_NH1_without_Chen/c05_ml" else "results/versions/V04_marco/compute/c05_ml"); FR <- file.path(WP, "reports/final_strategy_comparison/tables")
mi <- file.path(R, "model_inputs")
rds_same <- identical(readRDS(file.path(mi, "ml_matrix.rds")), readRDS(file.path(V4, "ml_matrix.rds")))
cat("ml_matrix.rds identical():", rds_same, "\n")
fsc_rows <- function(f) { x <- rd(file.path(FR, f)); x[x$strategy == "A1w", ] }
out <- bind_rows(
  data.frame(table = "ml_matrix.rds", rows_new = NA, rows_old = NA, verdict = if (rds_same) "IDENTICAL" else "DIFFERENT", max_abs_diff = NA, columns_differing = "", columns_only_in_one = ""),
  cmp("feature_table", rd(file.path(mi, "feature_table.tsv")), rd(file.path(V4, "feature_table.tsv")), "transcript_id"),
  cmp("gene_sets", rd(file.path(mi, "gene_sets.tsv")), rd(file.path(V4, "gene_sets.tsv")), "gene_ID"),
  cmp("extension_lengths", rd(file.path(mi, "extension_lengths.tsv")), rd(file.path(V4, "extension_lengths.tsv")), "transcript_id"),
  cmp("cv_folds", rd(file.path(mi, "cv_folds.tsv")), rd(FOLDREF), "gene_ID"),
  if (AN == "V05") bind_rows(
  cmp("perf individual_models", rd(file.path(R, "performance/individual_models.tsv")), fsc_rows("T02_individual_models.tsv"), "decision"),
  cmp("perf individual_long", rd(file.path(R, "performance/individual_models_long.tsv")), fsc_rows("T02_individual_models_long.tsv"), c("decision", "population", "metric")),
  cmp("perf combined_long", rd(file.path(R, "performance/combined_rules_long.tsv")), fsc_rows("T03_combined_rules_long.tsv"), c("decision", "population", "metric"))),
  cmp("cv heldout_probs", rd(file.path(R, "cross_validation/heldout_probs.tsv.gz")), rd(file.path(F, paste0("cv5x5/heldout_probs", SFX, ".tsv.gz"))), K3),
  cmp("cv inner_probs", rd(file.path(R, "cross_validation/inner_probs.tsv.gz")), rd(file.path(F, paste0("cv5x5/inner_probs", SFX, ".tsv.gz"))), K3),
  cmp("cv insample_probs", rd(file.path(R, "cross_validation/insample_probs.tsv.gz")), rd(file.path(F, paste0("cv5x5/insample_probs", SFX, ".tsv.gz"))), K3),
  cmp("cv fits", rd(file.path(R, "cross_validation/fits.tsv")), rd(file.path(F, paste0("cv5x5/fits", SFX, ".tsv"))), c("rep", "fold")),
  cmp("final probabilities", rd(file.path(R, "final_model/probabilities.tsv")), rd(file.path(V, "c05_ml/probabilities.tsv")), "gene_ID"),
  cmp("final inner_probs", rd(file.path(R, "final_model/inner_probs.tsv")), rd(file.path(F, "deploy/A1w/inner_probs.tsv")), "gene_ID"),
  cmp("final training_genes", rd(file.path(R, "final_model/training_genes.tsv")), rd(file.path(V, "c05_ml/training_genes.tsv")), "gene_ID"),
  cmp("final fit_info", rd(file.path(R, "final_model/fit_info.tsv")), rd(file.path(V, "c05_ml/fit_info.tsv")), "strategy"),
  cmp("predictions", rd(file.path(R, "candidates/predictions.tsv")), rd(file.path(V, "c05_ml/predictions.tsv")), "gene_ID"),
  cmp("score_thresholds", rd(file.path(R, "candidates/score_thresholds.tsv")), rd(file.path(V, "c06_scoring/score_thresholds.tsv")), "metric"),
  cmp("T3 unfiltered", rd(file.path(R, "candidates/scored_candidates_unfiltered.tsv")), rd(T3UNF), "transcript_id"),
  cmp("T3 catalogue", rd(file.path(R, "catalogue/scored_candidates_T3.tsv")), rd(file.path(V, "c06_scoring/scored_candidates_T3.tsv")), "transcript_id"),
  cmp("novel_removed_lowCDS", rd(file.path(R, "catalogue/novel_removed_lowCDS.tsv")), rd(file.path(V, "c06_scoring/novel_removed_lowCDS.tsv")), "transcript_id"),
  cmp("validation_agreement", rd(file.path(R, "catalogue/validation_agreement.tsv")), rd(file.path(V, "c05_ml/validation_agreement.tsv")), "how_many_models_predicted"))
print(out[, 1:6], row.names = FALSE)
f <- file.path(commandArgs(TRUE)[1], paste0("verification_step3", if (AN == "V06") "_V06", ".tsv")); write.table(out, f, sep = "\t", quote = FALSE, row.names = FALSE); cat("->", f, "\n")
