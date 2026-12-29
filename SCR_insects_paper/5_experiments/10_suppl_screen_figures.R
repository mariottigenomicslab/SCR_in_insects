#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l40_screen_suppl_plots.R (working project). Change: paths are arguments
#   (data folder of script 9, figure folder); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figures S35, S36, S40, S41 - step 40: plots from the tables of l30_screen_suppl_data.R.
# Category: bioRxiv v1 original analysis (C18 screen). Change class: plotting only; layout RECONSTRUCTED from the
#   published pages (no original plotting code). Confidence icons of S40/S41 are transcribed (config), not computed.
# Usage: Rscript l40_screen_suppl_plots.R <repo_root> <RUN>  -> results/suppl_wetlab/figures/<RUN>/ (never overwrites)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggseqlogo) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 10_suppl_screen_figures.R <screen_data_dir> <figure_dir>")
dat  <- args[1]
od   <- args[2]
if (dir.exists(od) && length(list.files(od, pattern = "^S(22|23|27|28)"))) stop(od, " already has screen figures: use a new RUN")
dir.create(od, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) read.delim(file.path(dat, f), stringsAsFactors = FALSE, colClasses = c(structure_id = "character"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(od, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(od, paste0(name, ".png")), p, width = w, height = h, dpi = 150, bg = "white")
}
fmt <- function(r, p) sprintf("R = %.2f\np %s", r, ifelse(p < 2.2e-16, "< 2.2e-16", sprintf("= %.2g", p)))

# ---- S35 ------------------------------------------------------------------------------------------------------------
fr <- c(ultralow = "ultralow", low = "low", medium = "medium", high = "high")
A  <- rd("S35A_logFC.tsv") %>% mutate(fraction = factor(fraction, names(fr)))
Cs <- rd("S35A_correlations.tsv") %>% mutate(fraction = factor(fraction, names(fr)))
gcol <- c(frameshift = "#961A1A", sense = "#1A7319", "bona-fide" = "#6A75DE")
# S35 statistics as boxed plotmath labels (R_ctrl, p_ctrl, ...); the numbers are formatted exactly as in fmt()
fmt_sub <- function(r, p, s) sprintf('atop(R[%s]*" = %.2f", p[%s]*" %s")', s, r, s,
                                     ifelse(p < 2.2e-16, "< 2.2e-16", sprintf("= %.2g", p)))
rowA <- function(groups, set, line_col, sub) {
  fg <- filter(A, group %in% groups)
  ggplot(A, aes(rep1, rep2)) + geom_point(colour = "grey80", size = 0.25, alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
    geom_smooth(data = fg, method = "lm", formula = y ~ x, se = FALSE, colour = line_col, linewidth = 0.5) +
    geom_point(data = fg, aes(colour = group), size = 0.9) +
    geom_label(data = filter(Cs, set == !!set), aes(x = -Inf, y = Inf, label = fmt_sub(r, p, sub)), hjust = 0, vjust = 1,
               size = 2.6, colour = line_col, fill = alpha("white", 0.8), label.padding = unit(0.15, "lines"), parse = TRUE, inherit.aes = FALSE) +
    geom_label(data = filter(Cs, set == "all"), aes(x = Inf, y = -Inf, label = fmt_sub(r, p, "all")), hjust = 1, vjust = 0,
               size = 2.6, colour = "grey50", fill = alpha("white", 0.8), label.padding = unit(0.15, "lines"), parse = TRUE, inherit.aes = FALSE) +
    facet_wrap(~ fraction, nrow = 1, labeller = as_labeller(fr)) + coord_equal(xlim = c(-8, 8), ylim = c(-8, 8)) +
    scale_colour_manual(values = gcol, limits = names(gcol), guide = "none") + labs(x = "LogFC (rep1)", y = "LogFC (rep2)") + theme_classic(base_size = 11) +
    theme(strip.text = element_text(size = 11), axis.text = element_text(size = 10))   # font size only (author request 2026-12-09)
}
BC <- rd("S35BC_cpm.tsv"); Cbc <- rd("S35BC_correlations.tsv")
sc <- function(x, y, xl, yl, r) {
  d <- BC %>% filter(.data[[x]] > 0, .data[[y]] > 0) %>% mutate(x = log10(.data[[x]]), y = log10(.data[[y]]))
  ggplot(d, aes(x, y)) + geom_point(colour = "grey80", size = 0.25) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5) +
    geom_point(data = filter(d, group != "other"), aes(colour = group), size = 0.7) +
    annotate("label", x = Inf, y = -Inf, hjust = 1, vjust = 0, size = 2.9, colour = "grey40", label = fmt_sub(r$r, r$p, "all"),
             parse = TRUE) +
    scale_colour_manual(values = gcol, limits = names(gcol), guide = "none") + labs(x = xl, y = yl) + theme_classic(base_size = 11) + theme(axis.text = element_text(size = 10))
}
pB <- sc("unsorted1", "unsorted2", "log10 CPM (unsorted rep1)", "log10 CPM (unsorted rep2)", Cbc[1, ])
pC <- sc("unsorted1", "plasmid", "log10 CPM (unsorted rep1)", "log10 CPM (plasmid)", Cbc[2, ])
# one hand-built boxed key (Controls / SCR), as in the published page, in place of per-panel guides
key22 <- function() {
  x <- unit(0.5, "npc") - unit(11, "mm"); y <- function(mm) unit(0.5, "npc") + unit(mm, "mm")
  head <- function(t, mm) grid::textGrob(t, y = y(mm), gp = grid::gpar(fontsize = 10, fontface = "bold"))
  item <- function(g, mm) grid::gList(
    grid::pointsGrob(x, y(mm), pch = 16, size = unit(2.6, "mm"), gp = grid::gpar(col = gcol[[g]])),
    grid::textGrob(g, x + unit(3, "mm"), y(mm), just = "left", gp = grid::gpar(fontsize = 10)))
  grid::grobTree(grid::rectGrob(width = unit(30, "mm"), height = unit(30, "mm"), gp = grid::gpar(fill = NA, lwd = 1.2)),
                 head("Controls", 11), item("frameshift", 6), item("sense", 1.5), head("SCR", -4), item("bona-fide", -9))
}
p22 <- (rowA(c("frameshift", "sense"), "controls", "black", "ctrl") /
          rowA("bona-fide", "bona-fide", gcol[["bona-fide"]], "bf")) /
       (pB | pC | wrap_elements(full = key22(), ignore_tag = TRUE)) +
       plot_layout(heights = c(1, 1, 1.4)) + plot_annotation(tag_levels = list(c("A", "", "B", "C"))) &
       theme(plot.tag = element_text(size = 13, face = "bold"))
# 2026-12-09 (author request, layout only): larger fonts; bottom-row height 1.1 -> 1.4 so the B / C y titles clear the tags
save_fig(p22, "S35", 8, 7.5)

# ---- S36 ------------------------------------------------------------------------------------------------------------
S <- rd("S36_sequences.tsv")
logo <- function(seqs, labs, title = NULL) ggseqlogo(seqs, method = "bits", seq_type = "dna") +
  scale_x_continuous(breaks = 1:6, labels = labs) + labs(title = title) + theme_classic(base_size = 9) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 9))
up <- -6:-1; dn <- 4:9
p23 <- (logo(S$up, up, "Before stop") + ylab("library") | logo(S$down, dn, "After stop") + ylab(NULL)) /
       (logo(S$up[S$set == "hits"], up) + ylab("hits") | logo(S$down[S$set == "hits"], dn) + ylab(NULL))
save_fig(p23, "S36", 4.5, 3.6)

# ---- S40 / S41 ------------------------------------------------------------------------------------------------------
P  <- rd("S40_S41_cpm.tsv"); FC <- rd("S40_S41_log2FC.tsv")
lev <- c("Ultra low", "Low", "Medium", "High", "Unsorted", "Plasmid")
stop_lab <- c(TAA = "UAA", TAG = "UAG", TGA = "UGA")
icon <- c(yes = "✔", uncertain = "?", no = "✖")
activity <- function(fig) {
  d  <- P %>% filter(figure == c(S40 = "S27", S41 = "S28")[[fig]]) %>% mutate(x = match(fraction, lev), stop = stop_lab[stop_codon])
  sp <- c("dmel", sort(setdiff(unique(d$species), "dmel"))); d$species <- factor(d$species, sp)
  f  <- FC %>% filter(figure == c(S40 = "S27", S41 = "S28")[[fig]]) %>% mutate(stop = stop_lab[stop_codon])
  bg <- f %>% filter(stop_codon == native)
  ggplot(d, aes(x, log10cpm)) +
    # grey native-stop background mapped to fill so that it gets a "native stop" key, as in the published legend (2026-12-09)
    geom_rect(data = bg, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "native stop"), inherit.aes = FALSE) +
    scale_fill_manual(values = c("native stop" = "grey80"), name = NULL) +
    geom_boxplot(aes(group = x), outlier.shape = NA, width = 0.6, linewidth = 0.3, fill = NA) +
    geom_smooth(aes(colour = species, group = species), method = "loess", formula = y ~ x, span = 0.9,
                fill = "grey50", alpha = 0.25, linewidth = 0.4) +
    geom_point(aes(colour = species), size = 0.9, alpha = 0.85) +
    geom_label(data = f, aes(x = 6.4, y = 4.2, label = sprintf("log2FC = %.2f", log2FC)), hjust = 1, size = 2.3,
               label.size = 0.2, inherit.aes = FALSE) +
    geom_text(data = f, aes(x = 0.9, y = 4.1, label = icon[confidence]), size = 4, inherit.aes = FALSE) +
    facet_grid(symbol ~ stop) + scale_x_continuous(breaks = 1:6, labels = lev) + coord_cartesian(ylim = c(0, 4.4)) +
    labs(x = NULL, y = "log10(CPM + 1)", colour = "species") + theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.position = "bottom",
          strip.background = element_rect(fill = "white")) +
    guides(colour = guide_legend(nrow = 3, order = 1), fill = guide_legend(order = 2, override.aes = list(colour = "grey40")))
}
save_fig(activity("S40"), "S40", 6.5, 9)
save_fig(activity("S41"), "S41", 6.5, 5.2)

writeLines(c(paste("created", format(Sys.time())), capture.output(sessionInfo())), file.path(od, "sessionInfo_screen.txt"))
cat("wrote", od, "\n")
