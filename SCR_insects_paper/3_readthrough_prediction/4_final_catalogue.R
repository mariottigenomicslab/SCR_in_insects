#!/usr/bin/env Rscript
# =============================================================================
# Step 3.4  Final readthrough catalogue (Suppl. Table T3) and model agreement (input of Suppl. Table T5).
#
#   Expression filter  a NEW candidate (not a known conserved SCR gene) is kept only if its coding sequence has
#                      enough ribosome footprints: CDS density (mean CDS coverage) >= 0.001. Below this, the evidence
#                      for readthrough is unreliable. Known conserved SCR genes are always kept.
#   Tiers              tier 1: score >= 12, tier 2: 9-11, tier 3: 6-8, tier 4: < 6. The published 12/8/4 tiers are kept
#                      in the column tier_group_12_8_4.
#   Agreement          for the labelled genes held out in cross-validation (step 3.1): how often a gene called by
#                      1, 2 or 3 models is a true readthrough gene (mean over the 5 repeats).
#
# Reads   results/3_readthrough_prediction/{candidates,cross_validation}/ + feature_table
# Writes  results/3_readthrough_prediction/catalogue/
#           scored_candidates_T3.tsv   the catalogue (Suppl. Table T3)
#           novel_removed_lowCDS.tsv   new candidates removed by the expression filter
#           validation_agreement.tsv   precision by number of agreeing models
# Time    seconds.   Usage: Rscript --vanilla 3_readthrough_prediction/4_final_catalogue.R
#
# Provenance: behaviour-preserving copy of workflow/scripts/v05_build.R (catalogue and validation_agreement parts).
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
P <- file.path(RESULTS, "3_readthrough_prediction")
O <- file.path(P, "catalogue")
if (file.exists(file.path(O, "scored_candidates_T3.tsv"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
MIN_CDS <- 1e-3; BND <- c(12, 9, 6)
tierof <- function(s, b) ifelse(s >= b[1], "tier1", ifelse(s >= b[2], "tier2", ifelse(s >= b[3], "tier3", "tier4")))

ft <- read.delim(INPUTS$feature_table); ft <- ft[!duplicated(ft$gene_ID), ]; cds <- setNames(ft$mean_coverage_main, ft$gene_ID)
t3 <- read.delim(file.path(P, "candidates", "scored_candidates_unfiltered.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(t3$how_many_models_predicted >= 1), !any(t3$mutation_to_sense))
t3$cds_density <- unname(cds[t3$gene_ID]); stopifnot(!anyNA(t3$cds_density))
pass <- t3$Jungreis_predicted | t3$cds_density >= MIN_CDS
t3$tier_group_12_8_4 <- as.character(t3$tier_group)
t3$tier_group <- tierof(t3$final_score, BND); t3$score_max <- 15; t3$tier_boundaries <- "12/9/6"; t3$min_cds_novel <- MIN_CDS
w(t3[pass, ], file.path(O, "scored_candidates_T3.tsv"))
w(t3[!pass, ], file.path(O, "novel_removed_lowCDS.tsv"))
tt <- table(factor(t3$tier_group[pass], paste0("tier", 1:4)))

fo <- read.delim(INPUTS$cv_folds); G <- fo$gene_ID[!fo$zero]; lab <- setNames(fo$y, fo$gene_ID)
ho <- read.delim(gzfile(file.path(P, "cross_validation", "heldout_probs.tsv.gz"))) %>% filter(gene_ID %in% G) %>%
  group_by(rep, gene_ID) %>% summarise(k = sum(prob >= .5), .groups = "drop")
stopifnot(nrow(ho) == 5 * length(G))
va <- ho %>% mutate(y = lab[gene_ID] == "YES") %>% group_by(how_many_models_predicted = k) %>%
  summarise(n = n() / 5, positives = sum(y) / 5, negatives = sum(!y) / 5, .groups = "drop") %>% mutate(precision = positives / n)
w(va, file.path(O, "validation_agreement.tsv"))
log_msg("catalogue: ", sum(pass), " genes (", sum(t3$Jungreis_predicted[pass]), " conserved SCR); removed by the expression filter: ",
        sum(!pass), "; tiers 1-4: ", paste(tt, collapse = "/"), " -> ", O)
