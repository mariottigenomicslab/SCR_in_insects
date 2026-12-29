# bioRxiv v1 Figure 5 (revision Fig. 4): right panel, expression change in SCR+ vs SCR- samples per cluster.
# FAITHFUL COPY of M. Mariotti's activation_plot/boost_top_rotated_compact_threshold6_v6_xmin1p5.R (archive md5 75bce444...).
# v6 chosen because only it gives the published x axis (-1..3); all versions (v1-v6) give identical numbers.
# Only change: input path (his Mac path -> input/TE_with_SCR.tsv). Writes to the working directory.
# Parameters: genes with >= 6 SCR+ and >= 6 SCR- samples (main ORF); clusters with >= 12 genes (drops 4 and 5);
# per-gene log2FC of mean log2(expr + 0.1); 5-95 % trimming per metric x cluster BEFORE the paired one-sided Wilcoxon
# (Ribo > RNA), BH-adjusted; labels = (2^median - 1) * 100. See OQ60 for the trimming caveat.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

TE_with_SCR <- read.delim("input/TE_with_SCR.tsv")
min_samples <- 6
min_genes <- 12
top_cols <- c(Ribo = "#4C78A8", `RNA-Seq` = "#B65A5A")

pairwise_gene_effect <- TE_with_SCR %>%
  filter(SCR_group %in% c("SCR", "nSCR")) %>%
  mutate(
    ribo_log = log2(ribo_expr + 0.1),
    rna_log = log2(rna_expr + 0.1)
  )

gene_effect_mean <- pairwise_gene_effect %>%
  group_by(
    gene_ID, transcript_id, orf, tier_group, all_clusters_table,
    SCR_group, length_three_utr, length_five_utr
  ) %>%
  summarise(
    ribo = mean(ribo_log, na.rm = TRUE),
    rna = mean(rna_log, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = SCR_group, values_from = c(ribo, rna, n)) %>%
  mutate(
    ribo_logFC = ribo_SCR - ribo_nSCR,
    rna_logFC = rna_SCR - rna_nSCR,
    n_scr_samples = n_SCR,
    n_nscr_samples = n_nSCR
  )

analysis_base <- gene_effect_mean %>%
  filter(
    orf == "main_orf",
    n_scr_samples >= min_samples,
    n_nscr_samples >= min_samples,
    !is.na(ribo_logFC),
    !is.na(rna_logFC)
  ) %>%
  mutate(cluster = as.character(all_clusters_table))

cluster_n <- analysis_base %>%
  group_by(cluster) %>%
  summarise(n_genes = n_distinct(gene_ID), .groups = "drop") %>%
  mutate(cluster = factor(cluster, levels = as.character(1:8))) %>%
  arrange(cluster)

keep_clusters <- cluster_n %>% filter(n_genes >= min_genes) %>% pull(cluster) %>% as.character()

plot_df <- analysis_base %>%
  filter(cluster %in% keep_clusters) %>%
  pivot_longer(cols = c(ribo_logFC, rna_logFC), names_to = "metric", values_to = "logFC") %>%
  mutate(
    metric = recode(metric, ribo_logFC = "Ribo", rna_logFC = "RNA-Seq"),
    metric = factor(metric, levels = c("RNA-Seq", "Ribo")),
    cluster = factor(cluster, levels = keep_clusters)
  ) %>%
  group_by(metric, cluster) %>%
  filter(between(logFC, quantile(logFC, 0.05, na.rm = TRUE), quantile(logFC, 0.95, na.rm = TRUE))) %>%
  ungroup()

stats_df <- plot_df %>%
  select(gene_ID, transcript_id, cluster, metric, logFC) %>%
  pivot_wider(names_from = metric, values_from = logFC) %>%
  filter(!is.na(Ribo), !is.na(`RNA-Seq`)) %>%
  group_by(cluster) %>%
  summarise(
    p = suppressWarnings(wilcox.test(Ribo, `RNA-Seq`, paired = TRUE, alternative = "greater")$p.value),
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
    x = 3.05,
    y = 1.5
  )

labels_df <- plot_df %>%
  group_by(cluster, metric) %>%
  summarise(median_logFC = median(logFC, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    pct = (2^median_logFC - 1) * 100,
    label = sprintf("%+.0f%%", pct),
    x = 2.45,
    y = as.numeric(metric)
  )

facet_labels <- cluster_n %>%
  filter(as.character(cluster) %in% keep_clusters) %>%
  mutate(label = paste0("C", cluster, "  n=", n_genes))
facet_labeller <- setNames(facet_labels$label, as.character(facet_labels$cluster))

# FIG5_VIO_LABEL_X (layout only): left-aligned percentage labels at this x, clear of the violins; default = published position.
LX <- as.numeric(Sys.getenv("FIG5_VIO_LABEL_X", "NA")); XMAX <- 3.35; LH <- 0.5
if (!is.na(LX)) { labels_df$x <- LX; stats_df$x <- LX + 0.55; XMAX <- LX + 1.25; LH <- 0 }

p <- ggplot(plot_df, aes(x = logFC, y = metric, fill = metric)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50", linewidth = 0.25) +
  geom_jitter(
    position = position_jitter(width = 0, height = 0.06, seed = 1),   # fixed seed: repeated builds are identical
    alpha = 0.23,
    size = 0.28,
    color = "black",
    show.legend = FALSE
  ) +
  geom_violin(alpha = 0.42, linewidth = 0.28, trim = FALSE, scale = "width", show.legend = TRUE) +
  geom_boxplot(
    aes(color = metric),
    width = 0.16,
    linewidth = 0.28,
    outlier.shape = NA,
    alpha = 0.78,
    show.legend = FALSE
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    aes(group = metric),
    width = 0.16,
    fatten = 0,
    linewidth = 0.34,
    color = "black",
    position = position_dodge(width = 0.75),
    show.legend = FALSE
  ) +
  geom_text(
    data = labels_df,
    aes(x = x, y = y, label = label),
    hjust = LH,
    inherit.aes = FALSE,
    fontface = "bold",
    size = 3.17575,
    color = "black"
  ) +
  geom_text(
    data = stats_df,
    aes(x = x, y = y, label = signif),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 3.175,
    color = "black"
  ) +
  facet_grid(cluster ~ ., switch = "y", labeller = labeller(cluster = facet_labeller)) +
  coord_cartesian(xlim = c(-1.5, XMAX), clip = "off") +
  scale_fill_manual(values = top_cols) +
  scale_color_manual(values = top_cols) +
  scale_x_continuous(breaks = c(-1, 0, 1, 2, 3), minor_breaks = seq(-1.5, 3, by = 0.5), expand = expansion(mult = c(0.01, 0.01))) +
  guides(
    fill = guide_legend(title = NULL, override.aes = list(alpha = 0.9, linewidth = 0.3)),
    color = "none"
  ) +
  labs(x = "log2FC (SCR+ vs SCR-)", y = NULL) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(3.2, "mm"),
    legend.text = element_text(size = 9),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-3, 0, -2, 0),
    panel.spacing.y = unit(0.22, "mm"),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, size = 9, face = "bold", hjust = 0.5),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 9, margin = margin(t = 1.5)),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey70", linewidth = 0.22),
    panel.grid.minor.x = element_line(color = "grey82", linewidth = 0.18),
    plot.margin = margin(1, 3, 1, 1, "mm")
  )

ggsave("boost_top_rotated_compact_threshold6_v6_xmin1p5.pdf", p, width = as.numeric(Sys.getenv("FIG5_VIO_WIDTH", "2.0")), height = 5.95, useDingbats = FALSE)
write.table(cluster_n, "boost_top_rotated_compact_threshold6_cluster_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
