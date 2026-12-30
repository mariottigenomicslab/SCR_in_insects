#!/usr/bin/env Rscript
# Extra page (not a figure of the paper): where genes fall among the eight Figure 5 clusters - conserved SCR genes, the other Figure 5 genes, and ultrastop genes
# with SCR detected in >= 2 samples (assigned to the nearest cluster). Colours as Figure 1B/D. Classifier-rejected genes are not shown:
# the background read model was fitted on all of them, so their detections are not an independent control (authors' decision 2026-12-18).
# Copy of workflow/figures/suppl/s_fig5_background_page.R. The reference-gene counts are shipped data (1_input_data/computed/figure5_calls.tar.gz,
# background_per_cluster.tsv); their calculation is in the original analysis folder (workflow/analysis/fig5_scr_calls), not in this release.
# Usage: Rscript --vanilla extra_figure5_background_page.R <out_dir> <tag> <calls> <figure5_two_block_tables>
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE); stopifnot(length(a) == 4); OUT <- a[1]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
d <- fread(file.path(a[3], "background_per_cluster.tsv")); tr <- fread(file.path(a[4], "figure5_track_data.tsv"))
CL <- paste0("C", 1:8); stopifnot(setequal(unique(tr$cluster), CL))
cnt <- function(x) as.integer(table(factor(x, CL)))
neg <- function(r) { z <- d[reference == r][match(CL, cluster), negative_genes]; stopifnot(!anyNA(z)); z }
tab <- rbind(data.table(group = "Conserved SCR (Figure 5)", cluster = CL, genes = cnt(tr$cluster[tr$conserved])),
             data.table(group = "Other Figure 5 genes", cluster = CL, genes = cnt(tr$cluster[!tr$conserved])),
             data.table(group = "Ultrastop genes with SCR", cluster = CL, genes = neg("ultrastop")))
tab[, pct := 100 * genes / sum(genes), by = group]; tab[, total := sum(genes), by = group]
fwrite(tab, file.path(OUT, "S39_data.tsv"), sep = "\t")
lv <- tab[, .(group, total)][!duplicated(group)]
tab[, lab := factor(sprintf("%s (n = %d)", group, total), sprintf("%s (n = %d)", lv$group, lv$total))]
COL <- setNames(c("#1D700F", "#5e3c99", "#AB0202"), levels(tab$lab))
p <- ggplot(tab, aes(factor(cluster, CL), pct, fill = lab)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = COL) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Figure 5 cluster", y = "Genes in the cluster (% of group)") +
  theme_classic(base_size = 9) + theme(legend.title = element_blank(), legend.position = "top", legend.text = element_text(size = 7.5)) +
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(OUT, paste0("S39_", a[2], ".pdf")), p, width = 6.7, height = 3.6, device = cairo_pdf)
ggsave(file.path(OUT, paste0("S39_", a[2], ".png")), p, width = 6.7, height = 3.6, dpi = 300)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
