#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S26: aggregated Ribo-seq density over the last 24 nt of the 5'UTR (up to the start codon) for
# Tier 1,2 / Tier 3,4 / ultra stop / non SCR, RNase I and MNase (28-35 nt, per-sample P-site offsets).
# Category: figure regeneration for any analysis version. Data: the "tier_pairs" rows of window UTR5 (-24..23) in
# metagene_by_nuclease.tsv (workflow/scripts/c10_metagene_groups.py, the S9/S11 data = same aggregation as Fig. 1F);
# positions -24..0 are drawn (0 = first nt of the start codon), as in the published panel (x axis -25..0, y free).
# No original plotting code located (Metagene_analysis_ml_sets.Rmd not readable); layout transcribed from Document S1 p.14.
# Print width 6.7 in, canvas 8 x 4.4 in -> minimum 9.6 pt; all text >= 13 pt.
# Usage: Rscript --vanilla workflow/figures/suppl/s26_utr5_profile_page.R <metagene_by_nuclease.tsv> <out_dir> <tag>
# Outputs (never overwritten): S26_<tag>.pdf/.png, S26_data.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); inp <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S26_", tag, ".pdf")); if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cols <- c("Tier 1,2" = "#5e3c99", "Tier 3,4" = "#e66101", "ultra stop" = "#8B0000", "non SCR" = "grey70")
d <- read.delim(inp, check.names = FALSE) %>%
  filter(grouping == "tier_pairs", window == "UTR5", position <= 0, nuclease %in% c("RNase I", "MNase")) %>%
  mutate(group = factor(group, levels = names(cols)), panel = factor(paste("5'UTR", nuclease), levels = c("5'UTR RNase I", "5'UTR MNase")))
write.table(d, file.path(out, "S26_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# y zoom as published (start-codon peak runs off the top): 1.15 x the maximum over positions -24..-4, per panel
one <- function(pn, leg) {
  x <- d[d$panel == pn, ]; top <- 1.15 * max(x$density[x$position <= -4])
  ggplot(x, aes(position, density, colour = group)) + geom_line(linewidth = 0.8) +
    facet_wrap(~panel) + scale_colour_manual(values = cols, name = NULL) +
    scale_x_continuous(breaks = c(-25, -20, -15, -10, -5, 0)) +
    scale_y_continuous(labels = function(v) format(v, scientific = FALSE, drop0trailing = TRUE)) +
    coord_cartesian(xlim = c(-25, 0), ylim = c(0, top)) + labs(x = NULL, y = if (leg) "Ribo-seq density" else NULL) +
    theme_classic(base_size = 14) +
    theme(strip.background = element_rect(colour = "black"), strip.text = element_text(size = 14),
          axis.text = element_text(colour = "black", size = 13), legend.text = element_text(size = 13),
          legend.position = "bottom")
}
p <- patchwork::wrap_plots(one("5'UTR RNase I", TRUE), one("5'UTR MNase", FALSE), nrow = 1) + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(caption = "position (nt; 0 = first nt of the start codon)",
                             theme = theme(plot.caption = element_text(hjust = 0.5, size = 14))) & theme(legend.position = "bottom")
ggsave(page, p, width = 8, height = 4.4, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", page), p, width = 8, height = 4.4, dpi = 150)
message("S26 written to ", out)
