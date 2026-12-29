#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l20_luciferase_suppl_plots.R (working project). Change: paths are arguments
#   (data folder of script 7, figure folder); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figures S38, S39, S42, S44, S45, S49 - step 20: plots from the tables of l10_luciferase_suppl_data.R.
# Category: bioRxiv v1 original analysis (wet lab). Change class: plotting only (faithful port of the ggplot code in
#   all_luciferase_table_with_raw_values.R; brackets drawn with geom_segment instead of ggpubr::stat_pvalue_manual,
#   which is not in the project library; published hand edits such as panel letters are approximated).
# Usage: Rscript l20_luciferase_suppl_plots.R <repo_root> <RUN>   -> results/suppl_wetlab/figures/<RUN>/ (never overwrites)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 8_suppl_luciferase_figures.R <luciferase_data_dir> <figure_dir>")
dat  <- args[1]
od   <- args[2]
if (dir.exists(od) && length(list.files(od, pattern = "^S(25|26|29|30|31|37)"))) stop(od, " already has luciferase figures: use a new RUN")
dir.create(od, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) read.delim(file.path(dat, f), stringsAsFactors = FALSE)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(od, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(od, paste0(name, ".png")), p, width = w, height = h, dpi = if (name == "S49") 300 else 150, bg = "white")
}
stop_colors <- c(TGA = "#1f77b4", TAA = "#58388F", TAG = "#ff7f0e", TAAA = "#BF2B0D", FS = "#BF2B0D",
                 ATG_mut = "black", sense = "#2ca02c")
gene_order <- c("ADGF-A", "BI", "YEM", "DARK", "CG6282", "NACHRALPHA1", "UNC80", "LCP65AG2", "REB", "CG31140")
gene_lab   <- c("ADGF-A" = "Adgf-A", BI = "Bi", YEM = "Yem", DARK = "Dark", CG6282 = "CG6282", NACHRALPHA1 = "nAChRa1",
                UNC80 = "Unc80", LCP65AG2 = "Lcp65Ag2", REB = "Reb", CG31140 = "CG31140")
cond_levels <- c("stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut", "sense")
ylab_var <- c(Fluc = "Fluc (after stop)", Rluc = "Rluc (before stop)")
cell_lab <- c(S2 = "S2 cells", HEK293 = "Hek293 cells", C2C12 = "C2C12 cells")

# ---- bar panels (S38, S39, S42) ------------------------------------------------------------------------------------
# published_rows: indicator-row order, names and sense colour of the published S38 / S39 / S42 pages (S42 since 2026-12-09)
bar_panel <- function(V, Tt, cl, var, with_sense, published_rows) {
  d <- V %>% filter(cells == cl, variable == var) %>%
    mutate(symbol = factor(symbol, gene_order), x = factor(match(condition, cond_levels)))
  nr <- d %>% group_by(symbol, x) %>% summarise(NR = all(ND), y = 0, .groups = "drop") %>% filter(NR)
  ymax <- d %>% group_by(symbol) %>% summarise(ymax = max(value), .groups = "drop")
  br <- Tt %>% filter(cells == cl, variable == var, p.signif != "ns") %>%
    mutate(symbol = factor(symbol, gene_order), x1 = match(group1, cond_levels), x2 = match(group2, cond_levels)) %>%
    filter(x1 %in% as.integer(as.character(d$x)) | TRUE) %>%
    left_join(ymax, by = "symbol")
  # x positions are factor codes within each facet: map condition index -> position among the levels present
  pos <- d %>% distinct(symbol, x) %>% group_by(symbol) %>% arrange(as.integer(as.character(x)), .by_group = TRUE) %>%
    mutate(pos = row_number(), x = as.integer(as.character(x))) %>% ungroup()
  br <- br %>% left_join(rename(pos, x1 = x, p1 = pos), by = c("symbol", "x1")) %>%
    left_join(rename(pos, x2 = x, p2 = pos), by = c("symbol", "x2")) %>% filter(!is.na(p1), !is.na(p2))
  # bracket heights (layout only, 2026-12-09): per gene, brackets that overlap or touch horizontally go to different
  # levels (shortest first), one level = 11 % of the panel maximum, so that no two brackets or stars overlap
  # (was: ymax * (1 + 0.15 * k) in table order, which crowded brackets in low-signal genes)
  step <- 0.11 * max(d$value)
  br <- br %>% mutate(lo = pmin(p1, p2), hi = pmax(p1, p2)) %>% arrange(symbol, hi - lo, lo) %>% group_by(symbol) %>%
    mutate(level = { lv <- integer(n()); for (i in seq_len(n())) { k <- 0L
             while (any(lv[seq_len(i - 1)] == k & lo[seq_len(i - 1)] <= hi[i] & hi[seq_len(i - 1)] >= lo[i])) k <- k + 1L
             lv[i] <- k }; lv }) %>%
    ungroup() %>% mutate(y = ymax + step * (level + 1))
  # thin separators between gene facets, drawn on the facet edges (panel spacing 0) of the bar and indicator panels
  sep <- tibble(symbol = factor(levels(droplevels(d$symbol)), gene_order)) %>%
    mutate(r = if_else(row_number() < n(), Inf, NA_real_), l = if_else(row_number() > 1, -Inf, NA_real_)) %>%
    tidyr::pivot_longer(c(r, l), values_to = "xi") %>% filter(!is.na(xi))
  sep_layer <- geom_vline(data = sep, aes(xintercept = xi), colour = "grey55", linewidth = 0.35)
  p <- ggplot(d, aes(x, value)) +
    stat_summary(fun = mean, geom = "col", width = 1, alpha = 0.35, colour = "black", fill = "grey") +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.4, linewidth = 0.4) +
    geom_point(size = 0.9, alpha = 0.7) + sep_layer +
    geom_segment(data = br, aes(x = p1, xend = p2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = br, aes(x = (p1 + p2) / 2, y = y, label = p.signif), inherit.aes = FALSE, size = 2.6, vjust = 0.2) +
    geom_text(data = nr, aes(x, y, label = "NR"), inherit.aes = FALSE, size = if (published_rows) 1.9 else 2.6, vjust = -0.3, fontface = "bold") +
    facet_grid(~ symbol, scales = "free_x", space = "free_x", labeller = as_labeller(gene_lab)) +
    scale_x_discrete(expand = expansion(add = 0.8)) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    labs(x = NULL, y = ylab_var[[var]], title = cell_lab[[cl]]) +
    theme_classic(base_size = 9) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing.x = unit(0, "lines"),
          strip.background = element_blank(), strip.clip = "off", strip.text = element_text(angle = 30, hjust = 0.2, size = 8),
          plot.title = element_text(size = 9, face = "bold"), plot.margin = margin(2, 4, 0, 4))
  # annotation rows
  rows <- c("Stop codon", "Frameshift", "ATG_mut", if (with_sense) "Sense")
  an <- d %>% distinct(symbol, x, stop_codon, ATG_mutated) %>%
    left_join(pos %>% mutate(x = factor(x)), by = c("symbol", "x")) %>%
    { x <- .; bind_rows(
        x %>% filter(stop_codon %in% c("TGA", "TAA", "TAG")) %>% mutate(feat = "Stop codon", fill = stop_codon),
        x %>% filter(stop_codon == "TAAA") %>% mutate(feat = "Frameshift", fill = "TAAA"),
        x %>% filter(ATG_mutated == "YES") %>% mutate(feat = "ATG_mut", fill = "ATG_mut"),
        x %>% filter(stop_codon %in% c("CGA", "CAG")) %>% mutate(feat = "Sense", fill = "sense")) } %>%
    filter(feat %in% rows)
  cols <- stop_colors
  ylv <- rev(rows); ylb <- ylv
  if (published_rows) {   # bottom to top; only the display names change
    ylv <- c("Stop codon", "Frameshift", "ATG_mut", if (with_sense) "Sense")
    ylb <- if (with_sense) c("Stop codon", "frameshift", "ATG_mut", "sense") else ylv
    cols[["sense"]] <- "#00FF00"
  }
  pa <- ggplot(an, aes(pos, factor(feat, ylv, ylb), fill = fill)) + sep_layer + geom_point(shape = 21, size = 1.8, colour = "black") +
    scale_fill_manual(values = cols, guide = "none") + scale_x_continuous(expand = expansion(add = 0.8)) +
    facet_grid(~ symbol, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), strip.text = element_blank(),
          panel.spacing.x = unit(0, "lines"), plot.margin = margin(0, 4, 4, 4))
  p / pa + plot_layout(heights = c(3, 1))
}
stop_key <- function() {
  y <- c(0.8, 0.5, 0.2)
  wrap_elements(full = grid::grobTree(
    grid::rectGrob(gp = grid::gpar(fill = "white", lwd = 1.2)),
    grid::pointsGrob(rep(0.2, 3), y, pch = 16, size = unit(2.6, "mm"), gp = grid::gpar(col = stop_colors[c("TGA", "TAG", "TAA")])),
    grid::textGrob(c("UGA", "UAG", "UAA"), 0.38, y, just = "left", gp = grid::gpar(fontsize = 9))))
}
bars <- list(S38 = list(c("S2", "Fluc"), c("HEK293", "Fluc"), c("S2", "Rluc"), c("HEK293", "Rluc")),
             S39 = list(c("S2", "Fluc"), c("HEK293", "Fluc"), c("S2", "Rluc"), c("HEK293", "Rluc")),
             S42 = list(c("C2C12", "Fluc"), c("C2C12", "Rluc")))
for (f in names(bars)) {
  V <- rd(paste0(f, "_values.tsv")); Tt <- rd(paste0(f, "_ttests.tsv"))
  ps <- lapply(bars[[f]], function(s) wrap_elements(bar_panel(V, Tt, s[1], s[2], f != "S38", TRUE)))
  # boxed stop-codon key in the HEK293 Fluc block. UAA takes the colour of the plotted UAA dots (purple); the published
  # key shows it red, which is the frameshift colour.
  if (f != "S42") ps[[2]] <- ps[[2]] + inset_element(stop_key(), 0.925, 0.43, 0.998, 0.74, align_to = "full", ignore_tag = TRUE)
  save_fig(wrap_plots(ps, ncol = 1), f, 7.5, 2.6 * length(ps))
}

# ---- S44: SCR rate correlations -------------------------------------------------------------------------------------
lab_txt <- function(r, p) sprintf("R = %.2f, p = %.2g", r, p)
C30 <- rd("S44_correlations.tsv")
sc30 <- function(m, xc, yc, thr, r) {
  m <- m %>% mutate(col = ifelse(stop_codon == "TAAA", "FS", stop_codon), lab = gene_lab[symbol],
                    x = .data[[paste0("mean_rt_", xc)]], y = .data[[paste0("mean_rt_", yc)]],
                    xse = .data[[paste0("se_rt_", xc)]], yse = .data[[paste0("se_rt_", yc)]])
  ggplot(m, aes(x, y, colour = col, shape = ATG_mutated)) +
    geom_errorbar(aes(ymin = y - yse, ymax = y + yse), width = 0) + geom_errorbarh(aes(xmin = x - xse, xmax = x + xse), height = 0) +
    geom_point(size = 2.5, alpha = 0.85) + geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_smooth(data = filter(m, in_fit), aes(x, y), method = "lm", formula = y ~ x, se = FALSE, inherit.aes = FALSE,
                colour = "black", linewidth = 0.6) +
    geom_text_repel(data = filter(m, x > thr | y > thr), aes(label = lab), size = 2.6, show.legend = FALSE, max.overlaps = Inf, seed = 20261204) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2, size = 2.8,
             label = paste(sprintf("all: %s", lab_txt(r$r[1], r$p[1])), sprintf("excl. CG6282 + Dark FS: %s", lab_txt(r$r[2], r$p[2])), sep = "\n")) +
    scale_colour_manual(values = stop_colors, breaks = c("TGA", "TAG", "TAA", "FS"), labels = c("UGA", "UAG", "UAA", "FS"), name = NULL) +
    scale_shape_manual(values = c(NO = 16, YES = 17), name = "ATG mut") + expand_limits(x = 0, y = 0) +
    labs(x = sprintf("SCR rate in %s (%%)", xc), y = sprintf("SCR rate in %s (%%)", yc)) + theme_classic(base_size = 10)
}
p30 <- sc30(rd("S44_S2_C2C12_means.tsv"), "S2", "C2C12", 10, filter(C30, pair == "S2 vs C2C12")) +
       sc30(rd("S44_C2C12_HEK293_means.tsv"), "C2C12", "HEK293", 2.5, filter(C30, pair == "C2C12 vs HEK293")) +
       plot_layout(guides = "collect")
save_fig(p30, "S44", 9, 4)

# ---- S45: no-insert reporter ------------------------------------------------------------------------------------------
S45 <- rd("S45_values.tsv") %>% mutate(stop = factor(c(TGA = "UGA", TAG = "UAG", TAA = "UAA")[stop_codon], c("UGA", "UAG", "UAA")),
                                       cells = factor(cells, c("S2", "24B5-B8", "BG3", "HEK293", "C2C12")))
fill31 <- c(S2 = "grey", "24B5-B8" = "grey40", BG3 = "grey20", HEK293 = "#55A665", C2C12 = "white")
p31 <- function(v, sc, yl) {
  d <- filter(S45, variable == v) %>% mutate(value = value / sc)
  ggplot(d, aes(stop, value, fill = cells)) +
    stat_summary(fun = mean, geom = "col", width = 0.7, colour = "black", alpha = 0.8) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
    geom_jitter(position = position_jitter(width = 0.08, height = 0, seed = 20261204), size = 0.8) + facet_wrap(~ cells, scales = "free", nrow = 1) +
    scale_fill_manual(values = fill31, guide = "none") + labs(x = NULL, y = yl) + theme_classic(base_size = 10)
}
save_fig(p31("Fluc", 1e3, expression(Fluc~(after~stop)~"*"~10^3)) / p31("Rluc", 1e6, expression(Rluc~(before~stop)~"*"~10^6)),
         "S45", 9, 5)

# ---- S49: Rluc stop / sense ratios ------------------------------------------------------------------------------------
W <- rd("S49_ratios_wide.tsv") %>% mutate(col = ifelse(stop_codon == "TAAA", "FS", stop_codon), lab = c(gene_lab[c("ADGF-A", "DARK", "NACHRALPHA1")], BI = "bi", YEM = "yem")[symbol],
                                         lab = ifelse(symbol == "NO_INSERT", "no insert", lab))
C37 <- rd("S49_correlations.tsv")
theme_s37 <- theme_classic(base_size = 10) + theme(axis.text = element_text(size = 9, colour = "black"),
  axis.title = element_text(size = 10), plot.tag = element_text(size = 13, face = "bold"))
sc37 <- function(xc, yc, drop_nach, panel) {
  d <- W %>% filter(is.finite(.data[[xc]]), is.finite(.data[[yc]]), !(drop_nach & symbol == "NACHRALPHA1")) %>%
    mutate(x = .data[[xc]], y = .data[[yc]])
  r <- C37[startsWith(C37$pair, paste0("panel ", panel, ":")), ]
  ggplot(d, aes(x, y, colour = col, shape = ATG_mutated)) + geom_point(size = 2.6, alpha = 0.85) +
    geom_text_repel(aes(label = lab), size = 3, show.legend = FALSE, max.overlaps = Inf, seed = 20261204, box.padding = 0.3, force = 3, max.time = 3, max.iter = 1e5,
                    min.segment.length = 0.25, segment.size = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_smooth(aes(x, y), method = "lm", formula = y ~ x, se = FALSE, inherit.aes = FALSE, colour = "black", linewidth = 0.6) +
    scale_colour_manual(values = stop_colors, limits = c("TAA", "FS", "TAG", "TGA"), labels = c("UAA", "FS", "UAG", "UGA"), name = NULL) +
    scale_shape_manual(values = c(NO = 16, YES = 17), name = "ATG mut") + expand_limits(x = 0, y = 0) +
    labs(x = sprintf("Rluc Stop / Sense ratio (%s)", xc), y = sprintf("Rluc Stop / Sense ratio (%s)", yc), tag = panel) +
    theme_s37 +
    # both keys sit inside panel A only (panel A holds all four colour classes), as on the published page
    (if (panel == "A") list(
       guides(shape = guide_legend(order = 1, position = "inside", theme = theme(legend.justification.inside = c(0, 1),
                                   legend.position.inside = c(0.02, 0.91))),
              colour = guide_legend(order = 2, position = "inside", theme = theme(legend.justification.inside = c(1, 0),
                                    legend.position.inside = c(0.99, 0.02)))),
       theme(legend.box.background = element_blank(), legend.background = element_rect(colour = "black", linewidth = 0.4),
             legend.key.size = unit(3.8, "mm"), legend.margin = margin(2, 3, 2, 2), legend.title = element_text(size = 10),
             legend.text = element_text(size = 9)))
     else theme(legend.position = "none"))
}
# B (S57): author's layout (three cell lines, linear axis, one point per construct pair); values and test as Fig. 6A
Bm <- rd("S49B_pairs.tsv") %>% pivot_longer(c(stop, FS), names_to = "cat", values_to = "ratio") %>%
  left_join(rd("S49B_wells.tsv") %>% distinct(cells, symbol, ATG_mutated, cat, stop_codon), by = c("cells", "symbol", "ATG_mutated", "cat")) %>%
  mutate(cat = factor(cat, c("stop", "FS")), col = ifelse(cat == "FS", "FS", stop_codon))
NIb <- rd("S49B_noinsert.tsv") %>% mutate(cat = factor("stop", c("stop", "FS")))
Wb <- rd("S49B_wilcoxon.tsv") %>% left_join(Bm %>% group_by(cells) %>% summarise(y = max(ratio), .groups = "drop"), by = "cells") %>%
  mutate(lab = sprintf("n = %d\np = %s", n_pairs, ifelse(p < 0.1, sprintf("%.3f", p), sprintf("%.2f", p))), y = ifelse(cells == "S2", 1.3, y))   # S2: above the line label
pB <- ggplot(Bm, aes(cat, ratio)) + geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.35) +
  geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.4) +
  geom_line(aes(group = interaction(symbol, ATG_mutated)), alpha = 0.5) +
  geom_point(aes(shape = ATG_mutated, colour = col), size = 2.3) +
  geom_point(data = NIb, aes(colour = stop_codon), size = 2.3) +
  geom_text(data = Wb, aes(x = 1.5, y = y + 0.08, label = lab), size = 9.5 / .pt, vjust = 0, lineheight = 0.95) +
  geom_label(data = data.frame(cells = "S2"), aes(x = 1.5, y = 1.13, label = "stop / sense = 1"), size = 8 / .pt, label.size = 0.2,
             inherit.aes = FALSE) +
  facet_wrap(~ cells) + scale_colour_manual(values = stop_colors, limits = c("TAA", "FS", "TAG", "TGA"), guide = "none") +
  scale_shape_manual(values = c(NO = 16, YES = 17), guide = "none") +
  scale_y_continuous(breaks = seq(0, 2.5, 0.5), limits = c(0, NA), expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "Rluc Stop / Sense ratio", tag = "B") + theme_s37 +
  theme(strip.text = element_text(size = 10), axis.text.x = element_text(size = 10), panel.spacing = unit(2, "mm"))
p37 <- (sc37("S2", "HEK293", FALSE, "A") | pB) + plot_layout(widths = c(0.85, 1))
p37 <- p37 / (sc37("S2", "C2C12", TRUE, "C") | sc37("HEK293", "C2C12", TRUE, "D")) /
       (sc37("S2", "C2C12", FALSE, "E") | sc37("HEK293", "C2C12", FALSE, "F"))
save_fig(p37, "S49", 8, 9)

writeLines(c(paste("created", format(Sys.time())), capture.output(sessionInfo())), file.path(od, "sessionInfo_luciferase.txt"))
cat("wrote", od, "\n")
