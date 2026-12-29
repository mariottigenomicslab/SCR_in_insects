#!/usr/bin/env Rscript
# =============================================================================
# Figure 1, panels B-E (data-driven panels; A is a schematic and F is the metagene, see fig1_F.R)
#
# Port of final_paper_figures.Rmd (identical in curated repo and user's R folder):
#   B  l.162-228  histogram of SCR score, conserved vs other, tier background ("histogram_jungreis_plot_version2_rotated", 5x5 in)
#   C  l.259-280  Venn of model predictions, unlabelled genes only ("venn_models_without_jungeis_after_scoring", 6x5 in)
#   D  l.587-862  model-support composition + 3 violins vs ultrastop/nSCR with Wilcoxon stars (24x5 in, 4 panels)
#   E  l.868-1107 paired violins canonical CDS vs SCR extension by tier (30x5 in, 4 panels)
# Group definitions as in the notebook:
#   tiers from the scored table (T3 set, >= 1 model); ultrastop = ALL transcripts of the ultrastop feature table
#   (assigned before tiers, as originally); nSCR = remaining transcripts of the ML feature table.
# Usage: Rscript --vanilla workflow/figures/fig1_BCDE.R <run_dir> <ultrastop_features.tsv> <out_dir>
#   run_dir: results (original inputs) | results/versions/V01_faithful/tables | results/common/corrected_processing/corrected_baseline
# Outputs: panel PDFs at the original sizes, *_data.tsv (plotted data) and fig1_numbers.tsv (values for validation).
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggvenn); library(ggsignif)
  library(ggnewscale); library(patchwork); library(gridExtra); library(scales)
})
pdf(NULL)   # ggplotGrob/arrangeGrob need a device; without this R writes a stray Rplots.pdf
args <- commandArgs(TRUE); run <- args[1]; us_file <- args[2]; out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
nums <- list(); note <- function(panel, item, value) nums[[length(nums) + 1]] <<- data.frame(panel, item, value = as.character(value))

# ---- inputs ----
scored <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
utr3 <- read.table(file.path(WP, "data/inputs/curated_repo/tables/3utrs_length"), quote = "\"", comment.char = ""); colnames(utr3) <- c("length_three_utr", "transcript_id")
utr5 <- read.table(file.path(WP, "data/inputs/curated_repo/tables/5utrs_length"), quote = "\"", comment.char = ""); colnames(utr5) <- c("length_five_utr", "transcript_id")
feat <- read.delim(file.path(run, "c05_ml/feature_table.tsv"), stringsAsFactors = FALSE)       # = per_sample_plus_average_new_version.tsv
us_tab <- read.delim(us_file, stringsAsFactors = FALSE)
# Ultrastop reference (user decision 2026-12-03): v1 definition = ultrastop transcripts that are not conserved SCR
# (SCR_status != YES) and have CDS and extension coverage > 0 (the v1 ML script removed zero-coverage genes before any
# figure). No effect on v1 tables (zeros and YES already absent). ULTRA_RULE=all restores the unfiltered behaviour.
ULTRA_RULE <- Sys.getenv("ULTRA_RULE", "v1_nonzero"); stopifnot(ULTRA_RULE %in% c("v1_nonzero", "all"))
ultra_tids <- unique(us_tab$transcript_id)
if (ULTRA_RULE == "v1_nonzero" && "SCR_status" %in% names(us_tab)) ultra_tids <- setdiff(ultra_tids, us_tab$transcript_id[us_tab$SCR_status == "YES"])
prec <- read.delim(file.path(run, "c06_scoring/tier_precision_T5.tsv"), stringsAsFactors = FALSE)

# Score scale: published 15-point score (tiers >= 12 / 8 / 4) or the revised R2 score (decision S13; 3 + number of
# evidence axes, tiers taken from the scored table). Tier boundaries are derived from the table so both work.
revised <- "score_max" %in% names(scored) || any(grepl("^ax_.*_score$", names(scored)))   # R2 / R3 (S13, S14)
SCORE_MAX <- if ("score_max" %in% names(scored)) scored$score_max[1] else if (revised) 3 + sum(grepl("^ax_.*_score$", names(scored))) else 15
tier_of <- function(s) case_when(s >= 12 ~ "tier1", s >= 8 ~ "tier2", s >= 4 ~ "tier3", TRUE ~ "tier4")
v5 <- scored %>% mutate(tier_group = if (revised) as.character(tier_group) else tier_of(final_score),
                        Jungreis_predicted = as.character(Jungreis_predicted)) %>%
  filter(how_many_models_predicted != 0)
tier_min <- sapply(c("tier1", "tier2", "tier3"), function(t) min(v5$final_score[v5$tier_group == t]))   # lowest score of each tier

# ================= B: score histogram =================
pB <- ggplot(v5, aes(x = final_score, fill = Jungreis_predicted, color = Jungreis_predicted)) +
  annotate("rect", xmin = tier_min[["tier1"]] - 0.5, xmax = SCORE_MAX + 1, ymin = -Inf, ymax = Inf, fill = "#5e3c99", alpha = 0.6) +
  annotate("rect", xmin = tier_min[["tier2"]] - 0.5, xmax = tier_min[["tier1"]] - 0.5, ymin = -Inf, ymax = Inf, fill = "#b2abd2", alpha = 0.6) +
  annotate("rect", xmin = tier_min[["tier3"]] - 0.5, xmax = tier_min[["tier2"]] - 0.5, ymin = -Inf, ymax = Inf, fill = "#fdb863", alpha = 0.6) +
  annotate("rect", xmin = 0, xmax = tier_min[["tier3"]] - 0.5, ymin = -Inf, ymax = Inf, fill = "#e66101", alpha = 0.6) +
  geom_histogram(binwidth = 1, center = 0, position = position_dodge(width = 1), color = "black") +
  scale_fill_manual(values = c("white", "#1D700F"), labels = c("FALSE" = "Other", "TRUE" = "Conserved SCR")) +
  scale_x_continuous(breaks = 1:SCORE_MAX, expand = c(0, 0), limits = c(0, SCORE_MAX + 1)) +
  coord_flip() + labs(x = "SCR score", y = "N genes", fill = NULL) +
  theme_classic(base_size = 20) +
  theme(legend.position = "top", legend.title = element_text(size = 20), legend.text = element_text(size = 20),
        axis.title = element_text(size = 20, color = "black"), axis.text = element_text(size = 18, color = "black"),
        panel.border = element_blank(), axis.line = element_line(linewidth = 0.6), plot.margin = margin(10, 15, 10, 10))
ggsave(file.path(out, "fig1B_score_histogram.pdf"), pB, width = 5, height = 5)
hb <- v5 %>% count(final_score, Jungreis_predicted); w(hb, "fig1B_data.tsv")
note("B", "score_max", SCORE_MAX); for (t in names(tier_min)) note("B", paste0("min_score_", t), tier_min[[t]])
# FIG1B_ULTRASTOP=1 (user request 2026-12-16): add held-out ultrastop controls to the histogram and a second number per
# tier: the share of the ultrastop controls placed in any tier (= passing the CDS >= 1e-3 expression cut-off AND called by
# >= 1 held-out classifier; V06: 110) that land in this tier (user request 2026-12-16, replaces the per-tier FP rate of 351
# in the label; the FP rate is still written to fig1_numbers.tsv). Data: fig1B_ultrastop_heldout.R. Default off.
US_B <- Sys.getenv("FIG1B_ULTRASTOP") == "1"
if (US_B) { ub <- read.delim(file.path(run, "c06_scoring/ultrastop_heldout_by_tier.tsv")); us_s <- read.delim(file.path(run, "c06_scoring/ultrastop_heldout_by_score.tsv"))
  w(us_s[us_s$class == "ultrastop", c("final_score", "n")], "fig1B_ultrastop_data.tsv"); note("B", "ultrastop controls (held-out, passing CDS >= 1e-3 cut-off)", ub$ultrastop_total[1])
  note("B", "ultrastop controls placed in a tier (label denominator)", sum(ub$ultrastop)) }
for (t in c("tier1", "tier2", "tier3", "tier4")) {
  p <- prec$estimated_precision[prec$tier_group == t]
  if (US_B) { i <- ub$tier == as.integer(sub("tier", "", t)); f <- ub$ultrastop[i] / sum(ub$ultrastop)
    note("B", paste0(t, " ultrastop FP rate (of ", ub$ultrastop_total[1], ")"), sprintf("%.1f%%", 100 * ub$FPR[i]))
    note("B", paste0(t, " label"), sprintf("%d (%.1f%% | %.1f%%)", sum(v5$tier_group == t), 100 * p, 100 * f))
  } else note("B", paste0(t, " label"), sprintf("%d (%.1f%%)", sum(v5$tier_group == t), 100 * p))
}

# ================= C: Venn (unlabelled genes) =================
un <- v5 %>% filter(Jungreis_predicted == "FALSE")
sets <- list(GBM = un$gene_ID[un$gbm_predicted], LG = un$gene_ID[un$lg_predicted], NNET = un$gene_ID[un$nnet_predicted])
pC <- ggvenn(sets, fill_color = c("white", "white", "white"), fill_alpha = 0.3, stroke_size = 0.6, set_name_size = 5,
             text_size = 5, show_percentage = FALSE) + theme_void() +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 24, face = "bold"), plot.margin = margin(10, 10, 10, 10))
ggsave(file.path(out, "fig1C_venn_models.pdf"), pC, width = 6, height = 5)
g <- un$gbm_predicted; l <- un$lg_predicted; n <- un$nnet_predicted
venn <- c(GBM_only = sum(g & !l & !n), LR_only = sum(!g & l & !n), NNET_only = sum(!g & !l & n), GBM_LR = sum(g & l & !n),
          GBM_NNET = sum(g & !l & n), LR_NNET = sum(!g & l & n), all_three = sum(g & l & n))
for (k in names(venn)) note("C", k, venn[[k]]); w(data.frame(region = names(venn), n = venn), "fig1C_data.tsv")
note("A", "unlabelled candidates", nrow(un))

# ================= D: model support + violins =================
df <- merge(merge(v5, utr3, "transcript_id"), utr5, "transcript_id")
df$final_score_group <- df$tier_group
models_cols <- c("0" = "white", "1" = "#DDDDDD", "2" = "#999999", "3" = "#555555")
sumtab <- df[df$how_many_models_predicted != 0, ] %>% count(final_score_group, how_many_models_predicted) %>%
  complete(final_score_group, how_many_models_predicted, fill = list(n = 0)) %>%
  group_by(final_score_group) %>% mutate(prop = n / sum(n) * 100) %>% ungroup() %>%
  mutate(how_many_models_predicted = factor(how_many_models_predicted))
w(sumtab, "fig1D_model_support_data.tsv")
for (i in seq_len(nrow(sumtab))) note("D", paste0(sumtab$final_score_group[i], " models=", sumtab$how_many_models_predicted[i]), sumtab$n[i])
common_theme <- theme_classic(base_size = 24) + theme(axis.line = element_line(color = "black"), axis.text = element_text(color = "black"),
  panel.grid = element_blank(), legend.position = "none", plot.margin = margin(6, 8, 6, 8))
model_cols <- c("black", "black", "white")
pA <- ggplot(sumtab, aes(x = final_score_group, y = prop, fill = how_many_models_predicted)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(prop > 10, paste0(n), ""), color = how_many_models_predicted), position = position_stack(vjust = 0.5), size = 6) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_fill_manual(values = models_cols) +
  scale_color_manual(values = model_cols, guide = "none") + labs(x = "", y = "% of genes", fill = "Models predicted") +
  common_theme + theme(legend.position = "top", legend.direction = "horizontal")

trim_outliers <- function(data, value_col, group_col = "final_score_group", lower = 0, upper = 0.95) {
  data %>% group_by(.data[[group_col]]) %>%
    mutate(q_low = quantile(.data[[value_col]], lower, na.rm = TRUE), q_high = quantile(.data[[value_col]], upper, na.rm = TRUE)) %>%
    ungroup() %>% filter(.data[[value_col]] >= q_low, .data[[value_col]] <= q_high)
}
tier_cols <- c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "#AB0202", "grey")
df_ribo <- merge(feat, v5[, c("gene_ID", "tier_group")], "gene_ID", all = TRUE) %>%
  mutate(final_score_group = case_when(transcript_id %in% ultra_tids ~ "ultra\nstop", is.na(tier_group) ~ "non\nSCR", TRUE ~ tier_group))
df_ribo$final_score_group <- factor(df_ribo$final_score_group, levels = c("tier1", "tier2", "tier3", "tier4", "ultra\nstop", "non\nSCR"))
df_ribo <- df_ribo[!is.na(df_ribo$transcript_id), ]
us_fail <- df_ribo$final_score_group == "ultra\nstop" & !(df_ribo$mean_coverage_main > 0 & df_ribo$mean_coverage_second > 0) %in% TRUE
note("D", "ultrastop rule", ULTRA_RULE); note("D", "ultrastop removed by v1 non-zero rule", if (ULTRA_RULE == "all") 0 else sum(us_fail))
if (ULTRA_RULE == "v1_nonzero") df_ribo <- df_ribo[!us_fail, ]
for (lv in levels(df_ribo$final_score_group)) note("D", paste0("n ", sub("\n", " ", lv)), sum(df_ribo$final_score_group == lv, na.rm = TRUE))

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS.")))
make_violin <- function(dat, y, ylab, cc, offset) {
  ct <- theme_classic(base_size = 28) + theme(panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA), axis.text = element_text(color = "black"))
  dtrim <- trim_outliers(dat, y)
  lv <- levels(dtrim$final_score_group)
  comps <- lapply(lv[lv != "ultra\nstop"], function(x) c("ultra\nstop", x))
  for (cp in comps) {                                   # the same test geom_signif runs, recorded for validation
    p <- wilcox.test(dtrim[[y]][dtrim$final_score_group == cp[1]], dtrim[[y]][dtrim$final_score_group == cp[2]])$p.value
    note("D", paste0(y, ": ultrastop vs ", sub("\n", " ", cp[2])), sprintf("%s (p=%.3g)", stars(p), p))
  }
  bp <- ggplot(dtrim, aes(x = final_score_group, y = .data[[y]], fill = final_score_group, color = final_score_group)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.8, color = "black") +
    scale_fill_manual(values = tier_cols) + scale_color_manual(values = tier_cols) + labs(x = NULL, y = ylab) + ct
  data_max <- max(dtrim[[y]], na.rm = TRUE)
  top <- if (cc == 0) data_max + offset else min(cc, data_max) + offset
  bp <- bp + geom_signif(comparisons = comps, map_signif_level = TRUE, y_position = seq(top * 0.6, top * 0.9, length.out = length(comps)),
                         test = wilcox.test, tip_length = 0.01, colour = "black", textsize = 4)
  # original Rmd: clip = "off" (tall violins then spill past the axis and were cropped by hand in Illustrator);
  # clip = "on" gives the published appearance directly. Brackets lie below top * 1.2, so nothing else changes.
  if (cc == 0) bp else bp + coord_cartesian(ylim = c(0, top * 1.2), clip = "on")
}
pB2 <- make_violin(df_ribo, "gini_second_main_ration", "Gini (SCR extension)/\nGini (Canonical ORF)", 0, 0.5)
pC2 <- make_violin(df_ribo, "percentage_of_non_zero_bp_second", "% of extension\ncovered by reads", 0, 0.5)
pD2 <- make_violin(df_ribo, "mean_coverage_second", "ribosome density\n(extension)", 0.0025, 0.00005)
w(df_ribo[, c("transcript_id", "gene_ID", "final_score_group", "gini_second_main_ration", "percentage_of_non_zero_bp_second", "mean_coverage_second")],
  "fig1D_violin_data.tsv")
cm <- theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))
clip <- function(p) { g <- ggplotGrob(p); g$layout$clip[g$layout$name == "panel"] <- "on"; g }
grobs <- list(clip(pA + theme(legend.position = "none", axis.title.x = element_blank()) + cm),
              clip(pB2 + theme(legend.position = "none", axis.title.x = element_blank()) + cm),
              clip(pC2 + theme(legend.position = "none") + cm), clip(pD2 + theme(legend.position = "none") + cm))
pc <- lapply(grobs, function(g) { p <- g$layout[g$layout$name == "panel", ]; p$l:p$r })
for (k in seq_len(max(lengths(pc)))) {
  mw <- do.call(unit.pmax, lapply(seq_along(grobs), function(i) if (k <= length(pc[[i]])) grobs[[i]]$widths[pc[[i]][k]] else unit(0, "pt")))
  for (i in seq_along(grobs)) if (k <= length(pc[[i]])) grobs[[i]]$widths[pc[[i]][k]] <- mw
}
figD <- arrangeGrob(grobs = grobs, ncol = 4)
ggsave(file.path(out, "fig1D_model_support_and_violins.pdf"), figD, width = 24, height = 5)

# ================= E: paired metrics CDS vs extension =================
num_vars <- c("stop_codon_identity_nt.main", "stop_codon_identity_nt.second", "seq_identity_nt.main", "seq_identity_prot.main",
              "seq_identity_nt.second", "seq_identity_prot.second", "CAI_main", "CAI_second")
dl <- df %>% pivot_longer(cols = all_of(num_vars), names_to = c("metric", "orf"), names_pattern = "(.+)[\\._](main|second)$", values_to = "value") %>%
  mutate(orf = factor(ifelse(orf == "main", "Canonical", "SCR extension"), levels = c("Canonical", "SCR extension")),
         final_score_group = factor(final_score_group, levels = c("tier1", "tier2", "tier3", "tier4")))
w(dl[, c("transcript_id", "final_score_group", "metric", "orf", "value")], "fig1E_data.tsv")
tier_colsE <- c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "grey")
plot_numeric_metric <- function(metric_name, ylab) {
  d <- dl %>% filter(metric == metric_name)
  bg <- d %>% distinct(final_score_group, orf) %>% mutate(x = as.numeric(final_score_group),
    xmin = ifelse(orf == levels(orf)[1], x - 0.5, x), xmax = ifelse(orf == levels(orf)[1], x, x + 0.5), ymin = -Inf, ymax = Inf, bg = orf)
  ggplot(d, aes(x = final_score_group, y = value, group = interaction(final_score_group, orf))) +
    geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = bg), inherit.aes = FALSE, alpha = 0.4, color = "black") +
    scale_fill_manual(values = c(Canonical = "grey", `SCR extension` = "grey25")) + new_scale_fill() +
    geom_violin(aes(fill = final_score_group), position = position_dodge(width = 1), width = 1, trim = TRUE, color = "black", linewidth = 0.5) +
    geom_boxplot(aes(fill = final_score_group), position = position_dodge(width = 1), width = 0.25, outlier.size = 0.5, alpha = 0.6,
                 color = "black", linewidth = 0.4) +
    scale_fill_manual(values = tier_colsE) + guides(fill = "none", linetype = "none") + labs(x = "", y = ylab) +
    theme_classic(base_size = 28) + theme(legend.position = "none", axis.text = element_text(colour = "black"),
      axis.title.y = element_text(margin = margin(r = 5)), plot.margin = margin(0, 0, 0, 0))
}
figE <- (plot_numeric_metric("stop_codon_identity_nt", "Conservation of stop") | plot_numeric_metric("CAI", "CAI") |
         plot_numeric_metric("seq_identity_nt", "nucleotide identity") | plot_numeric_metric("seq_identity_prot", "amino acid identity")) +
  plot_layout(guides = "collect") & theme(legend.position = "none", legend.title = element_blank())
ggsave(file.path(out, "fig1E_paired_metrics.pdf"), figE, width = 30, height = 5)
med <- dl %>% group_by(metric, orf, final_score_group) %>% summarise(median = round(median(value, na.rm = TRUE), 3), .groups = "drop")
w(med, "fig1E_medians.tsv")

w(bind_rows(nums), "fig1_numbers.tsv")
saveRDS(list(B = pB, C = pC, D = figD, E = figE,
             D_parts = list(pA, pB2, pC2, pD2),
             E_parts = list(plot_numeric_metric("stop_codon_identity_nt", "Conservation of stop"), plot_numeric_metric("CAI", "CAI"),
                            plot_numeric_metric("seq_identity_nt", "nucleotide identity"), plot_numeric_metric("seq_identity_prot", "amino acid identity"))),
        file.path(out, "fig1_panels.rds"))   # for fig1_full.R assembly
message("Figure 1 B-E written to ", out)
