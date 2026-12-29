#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S02: aggregated Ribo-seq profiles (read 5' ends, no P-site offset) for six read-length ranges
# (rows) in five windows around the start, first and second stop codons (columns); groups Tier 1,2 / Tier 3,4 /
# Ultra stop / Non-SCR.
# Category: figure regeneration for any analysis version. Data: S02_profiles.tsv of workflow/scripts/c10_regions_groups.py
# (port of custom_metagene_for_paper_numpy_with_all_the_lengths.py + ..._with_different_lengths.py, corrected sample set).
# No original plotting code located (Metagene_analysis_ml_sets.Rmd not readable); layout transcribed from Document S1 p.39:
# y free per panel; the three extension windows share one scale within a row with a floor of 0-0.002 (as published).
# Print width 6.7 in, canvas 12 x 14 in -> minimum 14.3 pt; all text >= 14.5 pt.
# Usage: Rscript --vanilla workflow/figures/suppl/s02_read_length_profiles_page.R <S02_profiles.tsv> <out_dir> <tag>
# Outputs (never overwritten): S02_<tag>.pdf/.png, S02_group_sizes.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); inp <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S02_", tag, ".pdf")); if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cols <- c("Tier 1,2" = "#5e3c99", "Tier 3,4" = "#e66101", "Ultra stop" = "#d7191c", "Non-SCR" = "grey70")
WL <- c("around start", "60 nt before 1st stop", "30 nt after 1st stop", "24 nt before 2nd stop", "30 nt after 2nd stop")
RL <- c("20_22", "20_26", "26_28", "28_35", "35_40", "20_40")
d <- read.delim(inp, check.names = FALSE) %>% mutate(group = factor(group, levels = names(cols)), window = factor(window, levels = WL))
write.table(d %>% distinct(read_lengths, window, group, n_transcripts), file.path(out, "S02_group_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
lab <- function(v) format(v, scientific = FALSE, drop0trailing = TRUE)
ps <- list()
for (r in RL) {
  dr <- d[d$read_lengths == r, ]; top_ext <- max(0.002, 1.02 * max(dr$density[dr$window %in% WL[3:5]]))
  for (w in WL) {
    x <- dr[dr$window == w, ]
    p <- ggplot(x, aes(position, density, colour = group)) + geom_line(linewidth = 0.6) +
      scale_colour_manual(values = cols, name = "Gene set", drop = FALSE) + scale_y_continuous(labels = lab, n.breaks = 4) + scale_x_continuous(n.breaks = 4) +
      labs(x = if (r == RL[length(RL)]) "Position (nt)" else NULL, title = w,
           y = if (w == WL[1]) paste0(sub("_", "-", r), " nt\nRibo-seq density") else NULL) +
      theme_classic(base_size = 14.5) +
      theme(plot.title = element_text(size = 14.5, hjust = 0.5), axis.text = element_text(size = 14.5, colour = "black"),
            axis.title.y = element_text(size = 14.5, face = "bold"), plot.margin = margin(2, 4, 2, 2))
    if (w %in% WL[3:5]) p <- p + coord_cartesian(ylim = c(0, top_ext))
    ps[[length(ps) + 1]] <- p
  }
}
pg <- wrap_plots(ps, ncol = 5, guides = "collect") & theme(legend.position = "top", legend.text = element_text(size = 14.5),
                                                         legend.title = element_text(size = 14.5))
ggsave(page, pg, width = 12, height = 14, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", page), pg, width = 12, height = 14, dpi = 150)
message("S02 written to ", out)
