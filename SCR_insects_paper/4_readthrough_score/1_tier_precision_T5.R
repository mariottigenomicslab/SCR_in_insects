#!/usr/bin/env Rscript
# =============================================================================
# Step 4.1  Estimated fraction of genuine readthrough genes per tier (Suppl. Table T5; labels in Fig. 1B).
#
#   From cross-validation (step 3.4) we know how often a gene called by 1, 2 or 3 models is a true readthrough gene
#   ("precision_k"). Each tier mixes genes called by 1, 2 or 3 models, so its expected precision is the weighted mean:
#       precision(tier) = sum_k n_k(tier) * precision_k / sum_k n_k(tier)
#   Caveat: precision_k is measured on labelled genes (47 % positives: 357 / 762). The true share of readthrough genes
#   among unlabelled genes is unknown and probably lower, so these are estimates, not genome-wide error rates.
#
# Reads   results/3_readthrough_prediction/catalogue/{scored_candidates_T3.tsv, validation_agreement.tsv}
# Writes  results/4_readthrough_score/tier_precision_T5.tsv
# Time    seconds.   Usage: Rscript --vanilla 4_readthrough_score/1_tier_precision_T5.R
# Provenance: behaviour-preserving copy of workflow/scripts/c06b_tier_precision.R.
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("config/paths.R")
C <- file.path(RESULTS, "3_readthrough_prediction", "catalogue"); O <- file.path(RESULTS, "4_readthrough_score")
f_out <- file.path(O, "tier_precision_T5.tsv")
if (file.exists(f_out)) stop("STOP: ", f_out, " exists (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
agree <- read.delim(file.path(C, "validation_agreement.tsv"))
agree$estimated_error <- agree$negatives / agree$n
t3 <- read.delim(file.path(C, "scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
t5 <- t3 %>%
  count(tier_group, how_many_models_predicted) %>%
  left_join(agree[, c("how_many_models_predicted", "precision", "estimated_error")], by = "how_many_models_predicted") %>%
  group_by(tier_group) %>%
  summarise(n_genes = sum(n),
            n_1_model = sum(n[how_many_models_predicted == 1]),
            n_2_models = sum(n[how_many_models_predicted == 2]),
            n_3_models = sum(n[how_many_models_predicted == 3]),
            estimated_precision = sum(n * precision) / sum(n),
            estimated_error_rate = sum(n * estimated_error) / sum(n), .groups = "drop") %>%
  arrange(tier_group)
t5$estimated_precision_rounded <- round(t5$estimated_precision, 3)
write.table(t5, f_out, sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(t5), row.names = FALSE)
