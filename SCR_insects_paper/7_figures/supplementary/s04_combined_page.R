# Suppl. Fig. S3 as one page, panels A and B side by side (layout of feature_importance_both.pdf).
# Plots the importance tables written by s04_feature_importance_page.R; nothing is fitted or recomputed.
# Usage: Rscript --vanilla 7_figures/supplementary/s04_combined_page.R <A_sorted.tsv> <B_sorted.tsv> <out_dir> <tag>
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 4); out <- args[3]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
panel <- function(f) {
  # Order (2026-12-16, user decision): both panels by median importance across GBM/LR/NNET, descending (ties: rank_sum),
  # as in the v1 code and the input tables; the same order is used by S6/S7.
  s <- read.delim(f) %>% arrange(desc(median_importance), rank_sum); pd <- s %>% select(feature_new, GBM, LR, NNET) %>% pivot_longer(-feature_new, names_to = "model", values_to = "importance") %>%
    mutate(feature_new = factor(feature_new, levels = s$feature_new))
  ggplot(pd, aes(importance, feature_new, colour = model)) + geom_line(aes(group = feature_new), colour = "grey70") + geom_point(size = 3.5) +
    scale_colour_manual(values = c(GBM = "#F8766D", LR = "#00BA38", NNET = "#619CFF")) + labs(x = "Relative importance", y = "Feature") +
    theme_classic(base_size = 17) +
    theme(axis.text = element_text(colour = "black", size = 13.5), axis.title = element_text(size = 17),
          legend.text = element_text(size = 15), legend.title = element_text(size = 16), plot.tag = element_text(size = 22, face = "bold"))
}
# Larger text (2026-12-16, user request): one shared legend above the panels so it never covers data points.
p <- (panel(args[1]) | panel(args[2])) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "top", legend.direction = "horizontal")
f <- file.path(out, paste0("S04_", args[4]))
ggsave(paste0(f, ".pdf"), p, width = 13.4, height = 9.7); ggsave(paste0(f, ".png"), p, width = 13.4, height = 9.7, dpi = 150)
writeLines(c(args[1:2], capture.output(sessionInfo())), file.path(out, "S04_combined_sessionInfo.txt"))
