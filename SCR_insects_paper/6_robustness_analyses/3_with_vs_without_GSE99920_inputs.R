#!/usr/bin/env Rscript
# =============================================================================
# 3_with_vs_without_GSE99920_inputs.R - inputs of figure S03 (panel E) and the classifier comparison of
# Supplementary Table T2 (second block): the same pipeline run WITH and WITHOUT the GSE99920 libraries.
# (Does excluding GSE99920 change the classifier features and the classifier performance?)
#
#  1. The classifier feature matrix of each run, as the models see it (RAW CDS Gini and the two Gini ratios built from
#     it; lib_prediction.R load_inputs) -> figure panel E (Spearman of each of the 32 features, with vs without).
#  2. Held-out classifier performance (5 x 5 cross-validation, the SAME fold assignment in both runs; call at 0.5):
#     accuracy, sensitivity, specificity per model and repeat over each run's training population (labelled genes
#     with extension reads in that run), then mean (SD) over the 5 repeats; also on the genes common to both runs.
#
# Provenance (release): generalisation of the working project's workflow/scripts/r01_v05_compare.R (whose run paths
#   were fixed to the V05 runs) to any pair of runs given as arguments; the feature matrix comes from
#   3_readthrough_prediction/lib_prediction.R load_inputs (copy of the same fsc_lib.R load_fsc code). Output files
#   renamed: A1w_features_<run> -> classifier_features_<run>, T2_additional2_classifier_heldout -> classifier_heldout_with_without.
#   Held-out tables with a 'strategy' column (working-project format) are restricted to strategy A1w.
# Usage (from SCR_insects_paper/):
#   Rscript --vanilla 6_robustness_analyses/3_with_vs_without_GSE99920_inputs.R <out_dir>
#     <with: model_inputs dir> <with: heldout_probs.tsv.gz> <with: folds.tsv>
#     <without: model_inputs dir> <without: heldout_probs.tsv.gz> <without: folds.tsv>
#   model_inputs dir = a folder with ml_matrix.rds, gene_sets.tsv, feature_table.tsv (step 3.0 output)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
a <- commandArgs(TRUE); stopifnot(length(a) == 7)
out <- a[1]; if (dir.exists(out)) stop("STOP: ", out, " exists (no overwriting)")
source("3_readthrough_prediction/lib_prediction.R")
RUN <- list(with = list(mi = a[2], ho = a[3], folds = a[4]), without = list(mi = a[5], ho = a[6], folds = a[7]))
for (f in unlist(lapply(RUN, function(r) c(file.path(r$mi, c("ml_matrix.rds", "gene_sets.tsv", "feature_table.tsv")), r$ho, r$folds))))
  if (!file.exists(f)) stop("input not found: ", f)
dir.create(out, recursive = TRUE)
wo <- function(x, f) w(x, file.path(out, f))
perf <- list()
for (k in names(RUN)) {
  INPUTS <- list(ml_matrix = file.path(RUN[[k]]$mi, "ml_matrix.rds"), gene_sets = file.path(RUN[[k]]$mi, "gene_sets.tsv"),
                 feature_table = file.path(RUN[[k]]$mi, "feature_table.tsv"))
  x <- load_inputs()$X; x[[LABEL]] <- NULL
  wo(data.frame(gene_ID = rownames(x), x, check.names = FALSE), paste0("classifier_features_", k, ".tsv"))
  fo <- read.delim(RUN[[k]]$folds); pop <- fo$gene_ID[!fo$zero]; y <- setNames(fo$y == "YES", fo$gene_ID)
  ho <- read.delim(gzfile(RUN[[k]]$ho))
  if ("strategy" %in% names(ho)) ho <- ho %>% filter(strategy == "A1w")
  ho <- ho %>% filter(gene_ID %in% pop)
  stopifnot(nrow(ho) == length(pop) * 5 * 3)
  perf[[k]] <- ho %>% mutate(run = k, truth = y[gene_ID], call = prob >= 0.5)
}
common <- intersect(unique(perf$with$gene_ID), unique(perf$without$gene_ID))
met <- function(d) d %>% group_by(run, model, rep) %>%
  summarise(n = n(), n_pos = sum(truth), accuracy = mean(call == truth), sensitivity = mean(call[truth]),
            specificity = mean(!call[!truth]), .groups = "drop")
by_rep <- bind_rows(met(bind_rows(perf)) %>% mutate(gene_set = "own training population"),
                    met(bind_rows(perf) %>% filter(gene_ID %in% common)) %>% mutate(gene_set = "common genes (paired)"))
wo(by_rep, "classifier_heldout_by_repeat.tsv")
tab <- by_rep %>% group_by(gene_set, run, model) %>%
  summarise(n_genes = n[1], n_conserved_SCR = n_pos[1], across(c(accuracy, sensitivity, specificity), list(mean = mean, sd = sd)), .groups = "drop") %>%
  mutate(across(matches("_(mean|sd)$"), ~ round(100 * .x, 2)))
wo(tab, "classifier_heldout_with_without.tsv"); print(as.data.frame(tab))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
