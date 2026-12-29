#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figures S9 (cumulative SCR-score thresholds) and S24 (tiers + ultrastop + non-SCR): aggregated Ribo-seq
# density in five windows, one row per nuclease (RNase I, MNase, RNase T1).
# Category: figure regeneration for any analysis version. Data: workflow/scripts/c10_metagene_groups.py (no BAM pass;
# same aggregation as main Fig. 1F). Layout after Document S1 p.10/12 (original R: Metagene_analysis_ml_sets.Rmd
# l.940-1160 "metagene_cumulative_*", one 17 x 5 in plot per nuclease, stacked on the page by hand).
#   windows  around start (-20..20) | 30 nt before 1st stop | 30 nt after 1st stop | 24 nt before 2nd stop | 30 nt after 2nd stop
#   y axes   free per window; the three extension windows share one scale within a nuclease row (as published)
#   size     12 x 9.5 in canvas; print 6.7 in -> min 14.2 pt: all text >= 15 pt.
# Usage: Rscript --vanilla workflow/figures/suppl/s22_s24_metagene_by_nuclease_page.R <metagene_by_nuclease.tsv> <out_dir> <tag>
# Outputs (never overwritten): S22_<tag>.pdf/.png, S24_<tag>.pdf/.png, S22_S24_group_sizes.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); inp <- args[1]; out <- args[2]; tag <- args[3]
pages <- file.path(out, paste0(c("S22_", "S24_"), tag, ".pdf"))
if (any(file.exists(pages))) stop("exists, refusing to overwrite")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.delim(inp, check.names = FALSE)
WL <- c(UTR5 = "around start", CDS = "before 1st stop", UTR3_first = "after 1st stop", UTR3_last = "before 2nd stop", region_after_stop = "after 2nd stop")
d <- d %>% filter(!(window == "UTR5" & (position < -20 | position > 20))) %>% mutate(win = factor(WL[window], levels = WL))
write.table(d %>% distinct(grouping, nuclease, n_samples, window, group, n_transcripts), file.path(out, "S22_S24_group_sizes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cols_thr <- c("Score > 2" = "#C0392B", "Score > 4" = "#E67E5A", "Score > 6" = "#F5B7A1", "Score > 8" = "#AED6F1",
              "Score > 10" = "#5499C7", "Score > 12" = "#1F4E89")
cols_tier <- c("Tier 1,2" = "#5e3c99", "Tier 3,4" = "#e66101", "ultra stop" = "#d7191c", "non SCR" = "grey70")   # published S24 legend (= Fig. 1F groups)
row_plot <- function(dd, cols, nuc, show_x, show_leg) {
  ext <- dd$win %in% WL[3:5]; ymax_ext <- max(dd$density[ext], na.rm = TRUE)
  ps <- lapply(levels(dd$win), function(wn) {
    x <- dd[dd$win == wn, ]
    p <- ggplot(x, aes(position, density, colour = group)) + geom_line(linewidth = 0.7) +
      scale_colour_manual(values = cols, name = NULL) + facet_wrap(~win) + labs(x = NULL, y = NULL) +
      theme_classic(base_size = 15) +
      theme(strip.background = element_rect(colour = "black"), strip.text = element_text(size = 15),
            axis.text = element_text(size = 14.5, colour = "black"), legend.position = "none",
            plot.margin = margin(2, 4, 2, 2))
    if (wn %in% WL[3:5]) p <- p + scale_y_continuous(limits = c(0, max(0.004, ymax_ext * 1.02)))   # published: 0-0.004
    if (!show_x) p <- p + theme(axis.text.x = element_text(size = 14.5))
    p })
  # legend top-anchored inside the panel and compacted, clear of the facet strip and the data (2026-12-09, layout only;
  # was c(0.6, 0.7) centred, key height 14 pt, default spacing/margins)
  if (show_leg) ps[[5]] <- ps[[5]] + theme(legend.position = "inside", legend.position.inside = c(0.62, 0.99),
                                           legend.justification.inside = c(0.5, 1), legend.text = element_text(size = 14.5),
                                           legend.background = element_rect(colour = "black"), legend.key.height = unit(12, "pt"),
                                           legend.key.spacing.y = unit(0, "pt"), legend.margin = margin(2, 5, 2, 3))
  wrap_plots(ps, nrow = 1)
}
make_page <- function(grp, cols, file) {
  dd <- d %>% filter(grouping == grp) %>% mutate(group = factor(group, levels = names(cols)))
  nucs <- intersect(c("RNase I", "MNase", "RNase T1"), unique(dd$nuclease))   # V06: no RNase T1 library (GSE99920 excluded)
  rows <- lapply(nucs, function(n) {
    r <- row_plot(dd[dd$nuclease == n, ], cols, n, TRUE, n == tail(nucs, 1))
    ttl <- ggplot() + annotate("text", x = 0, y = 0, label = n, fontface = "bold", size = 5.6) + theme_void()
    wrap_elements(full = wrap_plots(ttl, r, ncol = 1, heights = c(0.07, 1))) })
  pg <- wrap_plots(rows, ncol = 1) + plot_annotation(caption = "nucleotide position", theme = theme(plot.caption = element_text(hjust = 0.5, size = 15)))
  h <- 9.5 * (0.1 + 0.9 * length(nucs) / 3)                                  # 9.5 in for the published three rows
  ggsave(file, pg, width = 12, height = h, device = cairo_pdf)
  ggsave(sub("\\.pdf$", ".png", file), pg, width = 12, height = h, dpi = 150)
}
make_page("thresholds", cols_thr, pages[1]); make_page("tier_pairs", cols_tier, pages[2])
message("S9/S24 written to ", out)
