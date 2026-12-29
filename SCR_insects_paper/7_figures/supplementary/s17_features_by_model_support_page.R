#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S2 (manuscript layout): Ribo-seq ML features of the TRAINING genes (conserved SCR = positives,
# ultrastop = negatives) by the number of models (0-3) calling them SCR in-sample.
# Category: figure regeneration for any analysis version (faithful port; plotting only).
#
# Port of ML_final_version_very_final.R l.821-969 ("this is for Supplementary Figure S2"); caption media-1.pdf p.2.
#   data     training genes with in-sample predictions (<run>/c05_ml/predictions.tsv, role training_in_sample;
#            label YES = conserved SCR, NO = ultrastop) joined to <run>/c05_ml/feature_table.tsv
#   features mean coverage, % of non-zero bp and Gini of canonical CDS / SCR extension / negative control
#   style    violin (scale width, alpha by n models) + boxplot + jitter; per feature and n-model group values outside
#            Q1 - 1.5 IQR .. Q3 + 1.5 IQR removed (note: the outlier filter groups by n_models only, pooling
#            conserved and ultrastop, as in the script); facet rows = region, columns = class; theme_classic(11)
#   DISCREPANCY (documented): the script log10-transforms mean coverage (+1e-7), but the published panel shows linear
#            values (axis 0.00-0.04); the published (linear) version is reproduced. Panel titles, row labels
#            ("Canonical CDS", "SCR extension", "Neg control") and "model support" were page edits, drawn here in R.
#   Jitter is random in the script; set.seed(1) here, so point positions differ from the published page.
# Usage: Rscript --vanilla workflow/figures/suppl/s17_features_by_model_support_page.R <run_dir> <out_dir> <tag> [cds_gini]
#   cds_gini = table (default: column gini_main as stored) | raw (column gini_main_raw = the CDS Gini the V05 model uses;
#   USER DECISION 2026-12-04, DECISIONS S25: V05 S17 shows the raw CDS Gini, consistent with the model)
# Outputs (never overwritten): S17_<tag>.pdf/.png, S17_data.tsv, S17_numbers.tsv, S17_sessionInfo.txt
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 6.7 in, canvas 10 in -> minimum 11.9 pt on the canvas.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) %in% 3:4); run <- args[1]; out <- args[2]; tag <- args[3]
CDS_GINI <- if (length(args) == 4) args[4] else "table"; stopifnot(CDS_GINI %in% c("table", "raw"))
page <- file.path(out, paste0("S17_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
set.seed(1)

pr <- read.delim(file.path(run, "c05_ml/predictions.tsv"), stringsAsFactors = FALSE)
ft <- read.delim(file.path(run, "c05_ml/feature_table.tsv"), stringsAsFactors = FALSE); ft <- ft[!duplicated(ft$gene_ID), ]
if (CDS_GINI == "raw") { stopifnot("gini_main_raw" %in% names(ft)); ft$gini_main <- ft$gini_main_raw }   # S25
tr <- pr %>% filter(role == "training_in_sample") %>%
  mutate(n_models = factor((pred_GBM == "YES") + (pred_LR == "YES") + (pred_NNET == "YES"), levels = 0:3),
         class = ifelse(label == "YES", "Conserved\nSCR", "Ultrastop"))   # two lines: fits the strip at 12 pt
stopifnot(all(tr$gene_ID %in% ft$gene_ID))
REG <- c(main = "Canonical CDS", second = "SCR extension", neg = "Neg control")
FEAT <- c(mean_coverage_main = "cov|main", mean_coverage_second = "cov|second", mean_coverage = "cov|neg",
          percentage_of_non_zero_bp_main = "pct|main", percentage_of_non_zero_bp_second = "pct|second", percentage_of_non_zero_bp = "pct|neg",
          gini_main = "gini|main", gini_second = "gini|second", gini = "gini|neg")
d <- tr %>% select(gene_ID, class, n_models) %>% left_join(ft[, c("gene_ID", names(FEAT))], by = "gene_ID") %>%
  pivot_longer(all_of(names(FEAT)), names_to = "metric", values_to = "value") %>%
  mutate(kind = sub("\\|.*", "", FEAT[metric]), region = factor(REG[sub(".*\\|", "", FEAT[metric])], levels = REG))
num <- d %>% filter(metric == "mean_coverage_main") %>% count(class, n_models, name = "n_genes")
w(num %>% mutate(item = paste(class, "n_models", n_models)) %>% select(item, n_genes), "S17_numbers.tsv")
d <- d %>% group_by(metric, n_models) %>%
  mutate(Q1 = quantile(value, 0.25, na.rm = TRUE), Q3 = quantile(value, 0.75, na.rm = TRUE), IQR = Q3 - Q1) %>%
  filter(value >= Q1 - 1.5 * IQR, value <= Q3 + 1.5 * IQR) %>% ungroup()
w(d %>% select(gene_ID, class, n_models, metric, region, value), "S17_data.tsv")

plot_features <- function(k, title, strip_right) {
  ggplot(d %>% filter(kind == k), aes(x = n_models, y = value)) +
    geom_violin(aes(fill = class, alpha = n_models), trim = TRUE, scale = "width") +
    geom_boxplot(aes(fill = class), width = 0.3, outlier.shape = NA, alpha = 0.5, color = "grey20") +
    geom_jitter(size = 0.15, alpha = 0.2) +
    facet_grid(region ~ class, scales = "free_y") +
    scale_fill_manual(values = c("darkgreen", "darkred")) + scale_alpha_manual(values = c(0.1, 0.2, 0.4, 0.6)) +
    scale_y_continuous(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +   # decimals, as published
    theme_classic(base_size = 12) + labs(x = "", y = "", title = title) +
    theme(legend.position = "none", strip.text = element_text(face = "bold", size = 12), axis.text = element_text(size = 12, colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 13, margin = margin(2, 0, 4, 0)),
          plot.title.position = "panel", strip.text.y = if (strip_right) element_text(face = "bold", size = 12) else element_blank(),
          strip.background.y = if (strip_right) element_rect() else element_blank())
}
pg <- (plot_features("cov", "Aggregated read density", FALSE) | plot_features("pct", "% of the region covered with reads", FALSE) |
       plot_features("gini", "Gini coefficient", TRUE)) + plot_annotation(caption = "model support") &
  theme(plot.caption = element_text(hjust = 0.5, size = 12))
ggsave(page, pg, width = 10, height = 5.5)
ggsave(sub("\\.pdf$", ".png", page), pg, width = 10, height = 5.5, dpi = 600)
writeLines(capture.output(sessionInfo()), file.path(out, "S17_sessionInfo.txt"))
message("S2 written to ", out)
