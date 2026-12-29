#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S13: expression change in SCR+ vs SCR- samples (Ribo-seq vs RNA-seq log2FC) per Fig. 5 cluster,
# samples per gene, and per-cluster annotation tiles (UTR lengths, basal expression).
# Category: figure regeneration for any analysis version (FAITHFUL COPY).
# Source: M. Mariotti, data/inputs/scr-fig4/activation_plot/plot_activation_threshold6_blue_red_aligned_separator.R
#   (md5 89ba0e7f5e33296eed14165505eeee40; the variant with the separator after ALL and no tile legends = published S13).
# Changes (no scientific change): (1) input path -> argument (TE_with_SCR.tsv of the version's Fig. 5 run, built by
#   7_figures/figure5/fig5_te_table.R); (2) outputs -> <out_dir>, refuse to overwrite; (3) canvas 12 x 7 in as published, text
#   that would print below 8 pt at 6.7 in width enlarged (geom_text 3.5-4 mm -> 5.1 mm, annotation base size 14 -> 14.5; % labels stacked (Ribo above RNA-seq, coloured by metric) instead of side by side; tile rows taller); (4) stats_df and the
#   cluster sizes are written to TSV. Parameters as published: >= 6 SCR+ and >= 6 SCR- samples per gene; clusters with
#   < 12 genes in grey; paired one-sided Wilcoxon (Ribo > RNA) BH-adjusted (see OQ60 for the 5-95 % trimming caveat).
# Usage: Rscript --vanilla workflow/figures/suppl/s13_expression_change_page.R <TE_with_SCR.tsv> <out_dir> <tag>
# Outputs: S13_<tag>.pdf/.png, S13_stats.tsv, S13_cluster_sizes.tsv
# =============================================================================
args <- commandArgs(TRUE); stopifnot(length(args) == 3); te_in <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S13_", tag, ".pdf")); if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# ---- original code below (only the marked lines changed) ----
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
})

TE_with_SCR <- read.delim(te_in)   # change 1
CL <- sort(unique(TE_with_SCR$all_clusters_table))   # gene clusters present (published 1:8; Figure 5 may use another k)
min_samples <- as.integer(Sys.getenv("S13_MIN_SAMPLES", "6"))   # change 4: two-block Fig. 5 uses 3
top_cols <- c(Ribo = "#4C78A8", RNAseq = "#B65A5A")

pairwise_gene_effect <- TE_with_SCR %>%
  filter(SCR_group %in% c("SCR", "nSCR")) %>%
  mutate(
    ribo_log = log2(ribo_expr + 0.1),
    rna_log = log2(rna_expr + 0.1)
  )

gene_effect_mean <- pairwise_gene_effect %>%
  group_by(
    gene_ID,
    transcript_id,
    orf,
    tier_group,
    all_clusters_table,
    SCR_group,
    length_three_utr,
    length_five_utr
  ) %>%
  summarise(
    ribo = mean(ribo_log, na.rm = TRUE),
    rna = mean(rna_log, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = SCR_group,
    values_from = c(ribo, rna, n)
  ) %>%
  mutate(
    ribo_logFC = ribo_SCR - ribo_nSCR,
    rna_logFC = rna_SCR - rna_nSCR,
    n_scr_samples = n_SCR,
    n_nscr_samples = n_nSCR
  )

# Boost/logFC analysis: main_orf, min_samples in both SCR+ and SCR-.
analysis_base <- gene_effect_mean %>%
  filter(
    orf == "main_orf",
    n_scr_samples >= min_samples,
    n_nscr_samples >= min_samples,
    !is.na(ribo_logFC),
    !is.na(rna_logFC)
  ) %>%
  mutate(all_clusters_table = factor(all_clusters_table, levels = CL))

plot_df <- analysis_base %>%
  pivot_longer(
    cols = c(ribo_logFC, rna_logFC),
    names_to = "metric",
    values_to = "logFC"
  ) %>%
  mutate(metric = recode(metric, ribo_logFC = "Ribo", rna_logFC = "RNAseq")) %>%
  group_by(metric, all_clusters_table) %>%
  filter(
    between(
      logFC,
      quantile(logFC, 0.05, na.rm = TRUE),
      quantile(logFC, 0.95, na.rm = TRUE)
    )
  ) %>%
  ungroup()

plot_df_with_all <- bind_rows(
  plot_df %>% mutate(all_clusters_table = as.character(all_clusters_table)),
  plot_df %>% mutate(all_clusters_table = "ALL")
) %>%
  mutate(all_clusters_table = factor(all_clusters_table, levels = c("ALL", as.character(CL))))

analysis_with_all <- bind_rows(
  analysis_base %>% mutate(all_clusters_table = as.character(all_clusters_table)),
  analysis_base %>% mutate(all_clusters_table = "ALL")
) %>%
  mutate(all_clusters_table = factor(all_clusters_table, levels = c("ALL", as.character(CL))))

n_genes_df <- analysis_with_all %>%
  group_by(all_clusters_table) %>%
  summarise(n_genes = n_distinct(gene_ID), .groups = "drop") %>%
  mutate(
    x = as.numeric(all_clusters_table),
    label = paste0("n=", n_genes),
    y = 4.25
  )

low_n_bg <- n_genes_df %>%
  filter(all_clusters_table != "ALL", n_genes < 12) %>%
  transmute(
    xmin = x - 0.5,
    xmax = x + 0.5,
    ymin = -Inf,
    ymax = Inf
  )

stats_df <- plot_df_with_all %>%
  select(gene_ID, transcript_id, all_clusters_table, metric, logFC) %>%
  pivot_wider(names_from = metric, values_from = logFC) %>%
  filter(!is.na(Ribo), !is.na(RNAseq)) %>%
  group_by(all_clusters_table) %>%
  summarise(
    p = suppressWarnings(wilcox.test(Ribo, RNAseq, paired = TRUE, alternative = "greater")$p.value),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p, "BH"),
    signif = case_when(
      p_adj < .001 ~ "***",
      p_adj < .01 ~ "**",
      p_adj < .05 ~ "*",
      TRUE ~ "ns"
    ),
    x = as.numeric(all_clusters_table),
    y = as.numeric(Sys.getenv("S13_SIG_Y", "3.5"))
  )

labels_df <- plot_df_with_all %>%
  group_by(all_clusters_table, metric) %>%
  summarise(median_logFC = median(logFC, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    pct = (2^median_logFC - 1) * 100,
    label = sprintf("%+.0f%%", pct),
    cluster_pos = as.numeric(all_clusters_table),
    x = cluster_pos,                                              # change 3: stacked (Ribo above RNA-seq) instead of
    y = if_else(metric == "Ribo", 3.05, 2.7)                      # side by side at +-0.2 (would overlap at 8 pt print size)
  )

final_plot <- ggplot(plot_df_with_all, aes(x = all_clusters_table, y = logFC, fill = metric)) +
  geom_rect(
    data = low_n_bg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "grey80",
    alpha = 0.55
  ) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  geom_vline(xintercept = 1.5, color = "black", linewidth = 0.45) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.8, seed = 1),   # fixed seed (2026-12-09): reproducible dots, PDF = PNG
    alpha = 0.28,
    size = 0.6,
    color = "black",
    show.legend = FALSE
  ) +
  geom_violin(position = position_dodge(.8), alpha = .35, linewidth = 0.5, trim = FALSE) +
  geom_boxplot(
    aes(color = metric),
    width = .2,
    linewidth = 0.5,
    position = position_dodge(.8),
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_text(
    data = labels_df,
    aes(x = x, y = y, label = label, colour = metric),            # change 3: coloured by metric (stacked labels)
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5.1,   # change 3
    show.legend = FALSE
  ) + scale_colour_manual(values = top_cols, guide = "none") +
  geom_text(
    data = stats_df,
    aes(x = x, y = y, label = signif),
    inherit.aes = FALSE,
    size = 8,
    fontface = "bold",
    color = "black"
  ) +
  geom_text(
    data = n_genes_df,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 5.1,   # change 3
    fontface = "bold",
    color = "black"
  ) +
  coord_cartesian(ylim = c(NA, 4.45), clip = "off") +
  scale_fill_manual(values = top_cols) +
  scale_color_manual(values = top_cols) +
  labs(x = NULL, y = "log2FC (SCR+ vs SCR-)") +
  theme_classic(base_size = 20)

# Annotation tiles are calculated on the retained boost-analysis genes, matching the original structure.
annotation_df <- analysis_with_all %>%
  group_by(all_clusters_table) %>%
  summarise(
    median_ribo_nSCR = median(ribo_nSCR, na.rm = TRUE),
    median_rna_nSCR = median(rna_nSCR, na.rm = TRUE),
    median_three_prime_UTR = median(length_three_utr, na.rm = TRUE),
    median_five_prime_UTR = median(length_five_utr, na.rm = TRUE),
    n_genes = n_distinct(gene_ID),
    .groups = "drop"
  )

expr_tile_df <- annotation_df %>%
  select(all_clusters_table, median_ribo_nSCR, median_rna_nSCR) %>%
  pivot_longer(cols = c(median_ribo_nSCR, median_rna_nSCR), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, median_ribo_nSCR = "Ribo in SCR-", median_rna_nSCR = "RNAseq in SCR-"), y = metric)

utr_tile_df <- annotation_df %>%
  transmute(all_clusters_table, y = "3'UTR length", value = median_three_prime_UTR)

utr_tile_df_five <- annotation_df %>%
  transmute(all_clusters_table, y = "5'UTR length", value = median_five_prime_UTR)

expr_plot <- ggplot(expr_tile_df, aes(x = all_clusters_table, y = y, fill = value)) +
  geom_tile(color = "black", linewidth = 0.3, height = 0.9, alpha = 0.5) +
  geom_text(aes(label = round(value, 1)), size = 5.1) +   # change 3
  scale_fill_gradient(low = "white", high = "black", na.value = "grey90", name = "Median SCR-\nexpression") +
  scale_y_discrete(limits = c("RNAseq in SCR-", "Ribo in SCR-")) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 14.5) +   # change 3
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), legend.position = "none")

utr_plot <- ggplot(bind_rows(utr_tile_df, utr_tile_df_five), aes(x = all_clusters_table, y = y, fill = value)) +
  geom_tile(color = "black", linewidth = 0.3, height = 0.9, alpha = 0.5) +
  geom_text(aes(label = round(value, 0)), size = 5.1) +   # change 3
  scale_fill_gradient(low = "white", high = "black", na.value = "grey90", name = "Median UTR\nlength") +
  scale_y_discrete(limits = c("5'UTR length", "3'UTR length")) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 14.5) +   # change 3
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "none")

# Sample-count representation intentionally unfiltered by min_samples.
sample_count_base <- gene_effect_mean %>%
  filter(orf == "main_orf", !is.na(ribo_logFC), !is.na(rna_logFC)) %>%
  mutate(all_clusters_table = factor(all_clusters_table, levels = CL))

sample_count_df <- bind_rows(
  sample_count_base,
  sample_count_base %>% mutate(all_clusters_table = "ALL")
) %>%
  mutate(all_clusters_table = factor(all_clusters_table, levels = c("ALL", as.character(CL)))) %>%
  select(gene_ID, transcript_id, all_clusters_table, n_scr_samples, n_nscr_samples) %>%
  pivot_longer(cols = c(n_scr_samples, n_nscr_samples), names_to = "sample_group", values_to = "n_samples") %>%
  mutate(sample_group = recode(sample_group, n_scr_samples = "SCR+", n_nscr_samples = "SCR-"))

sample_count_plot <- ggplot(sample_count_df, aes(x = all_clusters_table, y = n_samples, fill = sample_group)) +
  geom_rect(
    data = low_n_bg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "grey80",
    alpha = 0.55
  ) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.45) +
  geom_hline(yintercept = min_samples, linetype = "dotted", color = "black", linewidth = 0.55) +
  geom_vline(xintercept = 1.5, color = "black", linewidth = 0.45) +
  geom_violin(position = position_dodge(.8), alpha = .25, linewidth = 0.35, trim = FALSE, scale = "width") +
  geom_boxplot(
    aes(color = sample_group),
    width = .18,
    linewidth = 0.35,
    position = position_dodge(.8),
    outlier.shape = NA,
    alpha = 0.65
  ) +
  scale_fill_manual(values = c("SCR+" = "#111111", "SCR-" = "#85C0FA")) +
  scale_color_manual(values = c("SCR+" = "#111111", "SCR-" = "#85C0FA")) +
  labs(x = NULL, y = "samples/gene") +
  theme_classic(base_size = 14.5) +   # change 3
  theme(legend.position = "right")

final_combined <- plot_grid(
  final_plot,
  sample_count_plot,
  utr_plot,
  expr_plot,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(3, 1.15, 0.8, 0.65)   # change 3 (was 0.5, 0.5: tile text larger)
)

ggsave(page, final_combined, width = 12, height = 7, device = cairo_pdf)   # changes 2-3   # change 3
ggsave(sub("\\.pdf$", ".png", page), final_combined, width = 12, height = 7, dpi = 200)   # change 3
write.table(n_genes_df %>% select(all_clusters_table, n_genes), file.path(out, "S13_cluster_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)   # change 2
write.table(stats_df, file.path(out, "S13_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)   # change 4
write.table(labels_df %>% select(all_clusters_table, metric, median_logFC, pct), file.path(out, "S13_percent_change.tsv"),   # median change SCR+ vs SCR- (the % labels)
  sep = "\t", quote = FALSE, row.names = FALSE)
