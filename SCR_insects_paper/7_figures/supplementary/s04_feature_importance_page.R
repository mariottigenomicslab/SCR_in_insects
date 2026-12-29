#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S3A (manuscript layout): caret variable importance of the 32 training features for GBM, LR
# and NNET, plus the feature ranking reused by Supplementary Figures S6/S7.
# Category: figure regeneration for any analysis version (faithful port; importance is read from stored models,
# nothing is refitted).
#
# Port of ML_final_version_very_final.R l.338-437 (S3A) / l.1290-1376 (S3B, same code with 36 features).
#   importance  caret::varImp(model)$importance$Overall (scaled 0-100) for each model
#   ranking     arrange(desc(median_importance), rank_sum) with median over the 3 models and rank_sum = sum of the
#               per-model ranks. DISCREPANCY (documented): the caption says "sorted by their maximum mean importance";
#               the code sorts by the median, which is what the published panel shows.
#   models      bioRxiv v1: the 80 % training-split models (c05_ml/models_80pct.rds). Versions without stored 80 %
#               models (e.g. V05 = FSC A1w) use their deploy (100 %) models; the model set is recorded in the outputs.
#   S3B (36 features with Gini-imputation indicators) needs a separate fit and is not produced here.
# Usage: Rscript --vanilla workflow/figures/suppl/s04_feature_importance_page.R <models.rds> <out_dir> <tag> <model_set_label> [A|B]
# Outputs (never overwritten): S04A_<tag>.pdf/.png, S04_importance_sorted.tsv (ranking for S6/S7), S04_sessionInfo.txt
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 3.35 in, canvas 5.2 in -> minimum 12.4 pt (feature labels 12.5 pt = 8.1 pt) on the canvas.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(stringr); library(caret); library(gbm); library(nnet) })
args <- commandArgs(TRUE); stopifnot(length(args) %in% 4:5); mf <- args[1]; out <- args[2]; tag <- args[3]; mlab <- args[4]
PANEL <- if (length(args) == 5) args[5] else "A"   # "B" = imputation-indicator sensitivity models (S3B)
page <- file.path(out, paste0("S04", PANEL, "_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
m <- readRDS(mf); stopifnot(all(c("GBM", "LR", "NNET") %in% names(m)))
all_imp <- bind_rows(lapply(c("GBM", "LR", "NNET"), function(k) {
  v <- varImp(m[[k]])$importance; data.frame(model = k, feature = rownames(v), Overall = v$Overall) }))
all_imp$feature <- gsub("`", "", all_imp$feature)
wide <- all_imp %>% pivot_wider(names_from = model, values_from = Overall, values_fill = 0) %>%
  mutate(mean_importance = (LR + GBM + NNET) / 3) %>% rowwise() %>% mutate(median_importance = median(c(LR, GBM, NNET))) %>% ungroup()
rk <- all_imp %>% group_by(model) %>% mutate(rank = rank(-Overall)) %>% ungroup() %>% group_by(feature) %>% summarise(rank_sum = sum(rank))
rename_feat <- function(f) case_when(
  str_ends(f, "_main") ~ str_replace(f, "_main$", "_canonical_CDS"),
  str_ends(f, "_second") ~ str_replace(f, "_second$", "_SCR_extension"),
  f == "gini_downstream_second_second_ration" ~ "gini_neg_ctrl_to_extension_ratio",
  f == "gini_second_main_ration" ~ "gini_canonical_extension_ratio",
  f == "gini_drop_off_RT_rate" ~ "gini_ratio_of_ratios",
  str_starts(f, "gini_second_was_imputed") ~ str_replace(f, "^gini_second_was_imputed", "gini_SCR_extension_was_imputed"),   # published S3B labels
  str_starts(f, "gini_was_imputed") ~ str_replace(f, "^gini_was_imputed", "gini_neg_control_was_imputed"),
  TRUE ~ paste0(f, "_neg_control"))
sorted <- merge(wide, rk, "feature") %>% arrange(desc(median_importance), rank_sum) %>%
  mutate(feature_new = rename_feat(feature), order = row_number(), model_set = mlab)
write.table(sorted, file.path(out, if (PANEL == "A") "S04_importance_sorted.tsv" else paste0("S04", PANEL, "_importance_sorted.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
pd <- sorted %>% select(feature_new, LR, GBM, NNET) %>% pivot_longer(c(LR, GBM, NNET), names_to = "model", values_to = "importance") %>%
  mutate(feature_new = factor(feature_new, levels = sorted$feature_new))
p <- ggplot(pd, aes(x = importance, y = feature_new, color = model)) + geom_point(size = 2) +
  geom_line(aes(group = feature_new), color = "grey70") + theme_classic(base_size = 12) + theme(axis.text = element_text(size = 12.5, colour = "black")) +
  labs(x = "Relative importance", y = "Feature", title = "") +
  theme(legend.position = c(0.75, 0.6))   # published: key inside the panel (page edit)
pd$model <- factor(pd$model, levels = c("GBM", "LR", "NNET"))
p <- p %+% pd + scale_color_manual(values = c(GBM = "#F8766D", LR = "#00BA38", NNET = "#619CFF"))
ggsave(page, p, width = 5.2, height = 7.5)
ggsave(sub("\\.pdf$", ".png", page), p, width = 5.2, height = 7.5, dpi = 150)
writeLines(c(paste("models:", mf), paste("model set:", mlab), capture.output(sessionInfo())), file.path(out, "S04_sessionInfo.txt"))
message("S04", PANEL, " written to ", out)
