#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figures S6 and S7 (manuscript layout): the 32 Ribo-seq ML features across SCR confidence groups,
# features 1-16 (S6) and 17-32 (S7) in the order of the S3A importance ranking.
# Category: figure regeneration for any analysis version (faithful port; plotting only).
#
# Port of ML_final_version_very_final.R l.1381-1619 (captions media-1.pdf p.6-7).
#   groups   conserved = conserved SCR genes (script: FlyBase/Jungreis list; here the positive training genes of the run
#            plus any T3 gene with Jungreis_predicted TRUE), assigned first; then ultrastop = transcripts of the
#            ultrastop feature table; then tier1-4 from the run's T3 (published 15-point score >= 12/8/4, or tier_group
#            when the T3 carries score_max); everything else in the feature table = non-SCR
#   values   NA features set to 0 (as in the script); per feature and group values outside Q1-1.5 IQR .. Q3+1.5 IQR removed
#   style    violin (trim, scale width, alpha 0.7) + boxplot, facet_wrap(ncol 4, free scales), theme_classic(11),
#            no x labels; colours darkgreen / tiers / #AB0202 / grey. Notebook size 12 x 8 in per figure.
#            The bottom key was a page edit; drawn here in R with the published wording.
#   order    S03_importance_sorted.tsv written by s04_feature_importance_page.R for the same version.
#   ULTRA_RULE (env, default v1_nonzero; user decision 2026-12-03): the ultrastop control keeps only transcripts with
#            mean_coverage_main > 0 AND mean_coverage_second > 0, as in v1 (ML script l.46-51 removed zero-coverage
#            genes before any figure). Failing ultrastop transcripts are left out (not moved to non-SCR). ULTRA_RULE=all
#            keeps every ultrastop transcript of the feature table. No effect on v1 tables (zeros already absent).
# Usage: Rscript --vanilla workflow/figures/suppl/s19_s20_feature_distributions_page.R <run_dir> <ultrastop_features.tsv> <S03_importance_sorted.tsv> <out_dir> <tag>
# Outputs (never overwritten): S19_<tag>.pdf/.png, S20_<tag>.pdf/.png, S19_S20_group_sizes.tsv, S19_S20_medians.tsv
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 6.7 in, canvas 10 in -> minimum 11.9 pt on the canvas.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(stringr) })
args <- commandArgs(TRUE); stopifnot(length(args) == 5)
run <- args[1]; us_file <- args[2]; imp_file <- args[3]; out <- args[4]; tag <- args[5]
pages <- file.path(out, paste0(c("S19_", "S20_"), tag, ".pdf"))
if (any(file.exists(pages))) stop("exists, refusing to overwrite: ", paste(pages[file.exists(pages)], collapse = ", "))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
pr <- read.delim(file.path(run, "c05_ml/predictions.tsv"), stringsAsFactors = FALSE)
cons <- union(pr$gene_ID[pr$role == "training_in_sample" & pr$label == "YES"], sc$gene_ID[as.character(sc$Jungreis_predicted) == "TRUE"])
ft <- read.delim(file.path(run, "c05_ml/feature_table.tsv"), stringsAsFactors = FALSE)
us_tab <- read.delim(us_file, stringsAsFactors = FALSE); ultra_tids <- unique(us_tab$transcript_id)
if (Sys.getenv("ULTRA_RULE", "v1_nonzero") == "v1_nonzero" && "SCR_status" %in% names(us_tab))   # exclude known conserved SCR
  ultra_tids <- setdiff(ultra_tids, us_tab$transcript_id[us_tab$SCR_status == "YES"])
imp <- read.delim(imp_file, stringsAsFactors = FALSE) %>% filter(!grepl("imputed", feature)) %>% arrange(order)
metrics <- imp$feature; stopifnot(length(metrics) == 32, all(metrics %in% names(ft)))
d <- ft[, c("gene_ID", "transcript_id", metrics)]
nz <- (ft$mean_coverage_main > 0 & ft$mean_coverage_second > 0) %in% TRUE   # evaluated before NA -> 0
d[metrics][is.na(d[metrics])] <- 0
d <- d %>% left_join(sc[, c("gene_ID", "tier_group")], by = "gene_ID") %>%
  mutate(tier_group = case_when(gene_ID %in% cons ~ "conserved", transcript_id %in% ultra_tids ~ "ultra\nstop",
                                is.na(tier_group) ~ "non\nSCR", TRUE ~ tier_group))
LV <- c("conserved", "tier1", "tier2", "tier3", "tier4", "ultra\nstop", "non\nSCR")
ULTRA_RULE <- Sys.getenv("ULTRA_RULE", "v1_nonzero"); stopifnot(ULTRA_RULE %in% c("v1_nonzero", "all"))
us_fail <- d$tier_group == "ultra\nstop" & !nz
message("ultrastop rule ", ULTRA_RULE, ": ", sum(us_fail), " ultrastop transcripts fail the v1 non-zero rule")
if (ULTRA_RULE == "v1_nonzero") d <- d[!us_fail, ]
d$tier_group <- factor(d$tier_group, levels = LV)
w(d %>% count(tier_group) %>% mutate(tier_group = sub("\n", " ", tier_group)), "S19_S20_group_sizes.tsv")
dl <- d %>% pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
  group_by(metric, tier_group) %>%
  mutate(Q1 = quantile(value, 0.25, na.rm = TRUE), Q3 = quantile(value, 0.75, na.rm = TRUE), IQR = Q3 - Q1) %>%
  filter(value >= Q1 - 1.5 * IQR, value <= Q3 + 1.5 * IQR) %>% ungroup() %>%
  mutate(feature_new = factor(str_replace(imp$feature_new[match(metric, imp$feature)], "^percentage", "%"),
                              levels = str_replace(imp$feature_new, "^percentage", "%")))
w(dl %>% group_by(feature_new, tier_group) %>% summarise(n = n(), median = signif(median(value), 4), .groups = "drop") %>%
    mutate(tier_group = sub("\n", " ", tier_group)), "S19_S20_medians.tsv")
tier_cols <- c("darkgreen", "#5e3c99", "#b2abd2", "#fdb863", "#e66101", "#AB0202", "grey")
labs_key <- c("conserved SCR", "Tier 1", "Tier 2", "Tier 3", "Tier 4", "ultrastop", "nonSCR")
brk <- function(s) vapply(s, function(z) { if (nchar(z) <= 16) return(z)   # two-line strip labels (readability at 12 pt)
  u <- gregexpr("_", z)[[1]]; k <- u[which.min(abs(u - nchar(z) / 2))]; paste0(substr(z, 1, k), "\n", substr(z, k + 1, nchar(z))) }, "")
make_plot <- function(fs) {
  ggplot(dl %>% filter(feature_new %in% fs), aes(x = tier_group, y = value, fill = tier_group)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.7, key_glyph = "rect") + geom_boxplot(width = 0.3, outlier.shape = NA, show.legend = FALSE) +
    facet_wrap(~feature_new, scales = "free", ncol = 4, labeller = as_labeller(brk)) +
    scale_y_continuous(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +   # decimals, as published
    scale_fill_manual(values = tier_cols, labels = labs_key, name = NULL) +
    theme_classic(base_size = 12) + labs(x = "", y = "") +
    theme(axis.text.x = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold", size = 12), axis.text = element_text(size = 12, colour = "black"), legend.text = element_text(size = 12),
          legend.box.background = element_rect(colour = "black"), legend.key.size = unit(10, "pt")) +
    guides(fill = guide_legend(nrow = 1))
}
lv <- levels(dl$feature_new)
for (i in 1:2) {
  p <- make_plot(lv[(16 * (i - 1) + 1):(16 * i)])
  ggsave(pages[i], p, width = 10, height = 8)
  ggsave(sub("\\.pdf$", ".png", pages[i]), p, width = 10, height = 8, dpi = 150)
}
writeLines(c(paste("importance:", imp_file), paste("model set:", imp$model_set[1]), capture.output(sessionInfo())),
           file.path(out, "S19_S20_sessionInfo.txt"))
message("S6/S7 written to ", out)
