#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l60_s33_mismatch_plot.R (working project). Change: paths are arguments
#   (data folder of script 11, figure folder); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figure S47 - step 60: plot (faithful port of the ggplot code of final_paper_figures.Rmd l.13600-13700).
# Category: bioRxiv v1 original analysis. Change class: plotting only (font sizes scaled to page size).
# Usage: Rscript l60_s33_mismatch_plot.R <repo_root> <RUN>  -> results/suppl_wetlab/figures/<RUN>/S47.{pdf,png}
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 12_suppl_proteomics_mismatch_figure.R <proteomics_data_dir> <figure_dir>")
dat <- args[1]; od <- args[2]
if (file.exists(file.path(od, "S47.pdf"))) stop(od, "/S47.pdf exists: use a new RUN")
dir.create(od, recursive = TRUE, showWarnings = FALSE)
lev <- c("1", "2", "3", "1+2", "1+3", "2+3", "1+2+3"); stop_lab <- c(TGA = "UGA", TAG = "UAG", TAA = "UAA")
P <- read.delim(file.path(dat, "S33_points.tsv")) %>% mutate(positions_label = factor(positions_label, lev))
H <- read.delim(file.path(dat, "S47_heatmap.tsv")) %>% mutate(positions_label = factor(positions_label, lev))
set.seed(1)
top <- ggplot(P, aes(positions_label, PeptideProphet_Probability)) +
  geom_jitter(alpha = 0.5, width = 0.4, size = 0.6) + geom_boxplot(width = 0.4, outlier.shape = NA, fill = NA) +
  geom_violin(fill = NA, linewidth = 0.3) + facet_wrap(~ stop_codon, labeller = labeller(stop_codon = stop_lab)) +
  theme_classic(base_size = 9) + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
tile <- function(col, lab, high, last = FALSE) {
  ggplot(H, aes(positions_label, lab, fill = .data[[col]])) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = .data[[col]]), size = 2.4) + facet_grid(. ~ stop_codon) +
    scale_fill_gradient(low = "white", high = high, guide = "none") + theme_classic(base_size = 9) +
    theme(strip.text = element_blank(), strip.background = element_blank(), axis.title = element_blank(),
          axis.text.x = if (last) element_text() else element_blank(), axis.ticks.x = if (last) element_line() else element_blank())
}
p <- top / tile("n_spectra", "# spectra", "#2166AC") / tile("n_genes", "# genes", "#1B9E77") /
  tile("spectra_per_gene", "spectra/gene", "#D95F02", TRUE) + plot_layout(heights = c(3, 0.55, 0.55, 0.55))
ggsave(file.path(od, "S47.pdf"), p, width = 8, height = 5.5, device = cairo_pdf)
ggsave(file.path(od, "S47.png"), p, width = 8, height = 5.5, dpi = 150, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo_S47.txt"))
cat("wrote", file.path(od, "S47.pdf"), "\n")
