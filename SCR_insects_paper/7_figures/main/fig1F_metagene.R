# Figure 1F - aggregated Ribo-seq profiles (metagene) for Tier 1-2, Tier 3-4, ultrastop and non-SCR genes.
#
# Biological purpose: readthrough genes should show ribosome density after the first (canonical) stop codon and a
# termination signal before the second (in-frame) stop; ultrastop and non-SCR genes should not.
#
# Port of Metagene_analysis_ml_sets.Rmd (readthrough_insects/R/Readthrough_project, chunk producing
# "metagene_for_main_figure.pdf", 17 x 5 in). Plotting logic, colours, labels, y-limits and layout kept as in the
# original. Only technical changes: reshape2::melt -> tidyr::pivot_longer (same long table); geom_line(size=) ->
# linewidth= (ggplot2 >= 3.4 name for the same parameter); input/output paths are arguments.
# Input: the five <label>_*_by_replicate_all.tsv tables from workflow/scripts/c10_metagene.py aggregate
#        (or the original tables in data/inputs/figures for the published version).
#
# Usage: Rscript --vanilla workflow/figures/fig1F_metagene.R <agg_dir> <out_dir> [label=ribo]
suppressPackageStartupMessages({ library(ggplot2); library(tidyr); library(dplyr); library(cowplot) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
agg_dir <- args[1]; out_dir <- args[2]; label <- if (length(args) >= 3) args[3] else "ribo"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

windows <- c(UTR5_coverage = "around start", CDS_coverage = "30 nt before first stop",
             UTR3_first_coverage = "30 nt after first stop", UTR3_last_coverage = "24 nt before second stop",
             region_after_stop = "30 nt after second stop")
metagene <- bind_rows(lapply(names(windows), function(w) {
  read.delim(file.path(agg_dir, sprintf("%s_%s_by_replicate_all.tsv", label, w))) |>
    pivot_longer(-position, names_to = "variable", values_to = "value") |>
    mutate(region = windows[[w]])
}))
# Ultrastop genes have no natural extension window, so their "24 nt before second stop" profile is identically 0
# (n = 0 transcripts); the published figure removed this line manually (Illustrator). Done here explicitly.
metagene <- metagene[!(metagene$region == windows[["UTR3_last_coverage"]] & metagene$variable == "ultra_set"), ]
metagene$variable <- factor(metagene$variable, levels = c("high_set", "low_set", "ultra_set", "nonrt_set"))
metagene$region <- factor(metagene$region, levels = unname(windows))
write.table(metagene, file.path(out_dir, "fig1F_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

legend_labels <- setNames(c("Tier 1,2", "Tier 3,4", "Ultra stop", "non SCR"),
                          c("high_set", "low_set", "ultra_set", "nonrt_set"))
cud_colors <- c("#5e3c99", "#e66101", "#AB0202", "darkgrey")   # final palette of the original chunk
# named, so that a window without one group (ultra_set before the 2nd stop) keeps the other groups' colours
cud_colors <- setNames(cud_colors, c("high_set", "low_set", "ultra_set", "nonrt_set"))
build_fig <- function(ts = 14, lw = 1.2) {   # ts/lw: text size and line width (14 / 1.2 = original chunk)
  txt <- theme(legend.position = "right", strip.text = element_text(size = ts), axis.text = element_text(size = ts),
               axis.title = element_text(size = ts), legend.text = element_text(size = ts), legend.title = element_blank())
  panels <- list()
  for (r in levels(metagene$region)) {
    p <- ggplot(metagene[metagene$region == r, ], aes(x = position, y = value, color = variable, group = variable)) +
      facet_wrap(~region, ncol = 1) + geom_line(linewidth = lw, alpha = 0.8) +
      scale_color_manual(values = cud_colors, labels = legend_labels) + labs(x = "", y = "") + theme_classic() + txt
    if (!grepl("CDS|5UTR|start|before first stop", r)) {   # 3' windows share a fixed y-range, as originally
      p <- p + coord_cartesian(ylim = c(0, 0.004)) + guides(color = guide_legend(ncol = 3))
    }
    panels[[r]] <- p
  }
  assign("F_PANELS", panels, envir = globalenv())                        # individual windows (for fig1_reference_layout.R)
  legend <- get_legend(panels[[length(panels)]])
  plot_grid(plot_grid(plotlist = lapply(panels, `+`, theme(legend.position = "none")), ncol = 5),
            legend, ncol = 1, rel_heights = c(4, 1))
}
final_plot <- build_fig()
saveRDS(F_PANELS, file.path(out_dir, "fig1F_window_panels.rds"))
ggsave(file.path(out_dir, "fig1F_metagene.pdf"), final_plot, width = 17, height = 5, bg = "white")
ggsave(file.path(out_dir, "fig1F_metagene.png"), final_plot, width = 17, height = 5, dpi = 300, bg = "white")
saveRDS(final_plot, file.path(out_dir, "fig1F_plot.rds"))
saveRDS(build_fig(ts = 26, lw = 2), file.path(out_dir, "fig1F_plot_assembly.rds"))   # larger fonts for the 30-in full-page layout (fig1_full.R)
cat("wrote", file.path(out_dir, "fig1F_metagene.pdf"), "\n")
