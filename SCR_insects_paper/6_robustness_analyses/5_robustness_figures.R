#!/usr/bin/env Rscript
# =============================================================================================================
# 5_robustness_figures.R - publication figures of the robustness analyses (Supplementary Figures S10, S05/S07,
# S06, S03).
#
# FOR THE READER
#   The scripts of this folder save every plotted number as a table. THIS script only draws: it reads those tables
#   (grouped heatmap with leave-one-out columns; five-window metagene with the Fig. 1F colours; two-panel violins
#   with significance brackets; five-panel GSE99920 sensitivity figure). No statistics are recomputed, except
#   drawing positions; panel D counts of S03 are re-tabulated from the saved per-transcript table (see the check at
#   the end). S05/S07 is skipped when its metagene table is absent.
#
# Usage (from SCR_insects_paper/; normally called by 6_robustness_analyses/run_robustness_analyses.sh):
#   Rscript --vanilla 6_robustness_analyses/5_robustness_figures.R <analysis_dir> <out_dir> <label>
#     analysis_dir  e.g. results/6_robustness_analyses
#     out_dir       new folder (refuses to overwrite)        label  version label printed in the log (e.g. V05)
# Inputs (all inside analysis_dir):
#   score_component_dependence/{component_correlation_spearman,lofo_individual,lofo_group}.tsv           -> S10
#   training_class_coverage/figure_data_S05_metagene.tsv                                  -> S05/S07 (all gene groups)
#   training_class_metagene_weighted/figure_data_S07_metagene_weighted.tsv (optional)      -> S05/S07_training
#   training_class_coverage/{figure_data_S06_coverage,S06_wilcoxon}.tsv                  -> S06
#   with_vs_without_GSE99920/figure/{compare_scores_with_vs_without,compare_B_score_difference,compare_E_feature_spearman,
#                            compare_summary}.tsv                                               -> S03 (A-E)
# Outputs: <out_dir>/<fig>.pdf + <fig>.png (600 dpi) for S10, S05/S07, S05/S07_training, S06, S03_without_GSE99920;
#   sessionInfo.txt. Sizes: 7.0 in wide (two-column page width), text >= 7 pt at print size.
# =============================================================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(ggforce) })
a <- commandArgs(TRUE); if (length(a) < 3) stop("usage: 5_robustness_figures.R <analysis_dir> <out_dir> <label>")
RD <- a[1]; OUT <- a[2]; LBL <- a[3]
if (dir.exists(OUT)) stop("STOP: ", OUT, " exists (no overwriting; use a new folder)")
dir.create(OUT, recursive = TRUE)
rd <- function(...) read.delim(file.path(RD, ...), stringsAsFactors = FALSE, check.names = FALSE)
FS <- 7                                                      # base text size (pt) at print size
th <- theme_classic(base_size = FS, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = "black", size = FS), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), strip.background = element_rect(fill = "grey90", colour = "grey30", linewidth = 0.3),
        strip.text = element_text(size = FS), legend.text = element_text(size = FS), legend.title = element_text(size = FS),
        plot.tag = element_text(size = FS + 2, face = "bold"))
save <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  cat("  ", name, sprintf("(%.1f x %.1f in)\n", w, h)) }
cat("robustness figures,", LBL, "->", OUT, "\n")

# ---- S10: dependence among score components + leave-one-feature-out (LOFO) -----------------------------------
comp <- c(GBM = "GBM prediction", LR = "Logistic regression", NNET = "Neural network",
          stop_reads = "Stop spanning reads", stop_reads_in_frame = "In-frame stop spanning", second_stop_peak = "Extension stop peak",
          stop1_conservation = "Canonical CDS stop identity", stop2_conservation = "Extension stop identity",
          extension_nt_identity = "Extension nt identity", extension_aa_identity = "Extension aa identity",
          GC3_CDS = "Canonical CDS GC3", GC3_extension = "Extension GC3", CAI_CDS = "Canonical CDS CAI", CAI_extension = "Extension CAI",
          extension_length = "Extension length")
grp_short <- c("Machine learning" = "ML", "Ribo-seq" = "Ribo-seq", "Conservation" = "Conservation", "Codon usage" = "Codon usage",
               "Extension length" = " ")
cm <- rd("score_component_dependence/component_correlation_spearman.tsv"); li <- rd("score_component_dependence/lofo_individual.tsv"); lg <- rd("score_component_dependence/lofo_group.tsv")
stopifnot(setequal(cm$component, names(comp)), setequal(li$component, names(comp)))
G <- setNames(grp_short[li$group], li$component); GL <- factor(unname(G[names(comp)]), levels = unique(grp_short))
long <- cm %>% pivot_longer(-component, names_to = "x", values_to = "rho") %>%
  mutate(y = factor(comp[component], levels = rev(comp)), xl = factor(comp[x], levels = comp),
         gy = factor(G[component], levels = levels(GL)), gx = factor(G[x], levels = levels(GL)))
GX <- c(levels(GL), "LOFO")                                   # LOFO columns = an extra facet column (labels stay aligned)
long <- long %>% mutate(gx = factor(as.character(gx), levels = GX))
lofo <- li %>% mutate(y = factor(comp[component], levels = rev(comp)), gy = factor(G[component], levels = levels(GL)),
                      gx = factor("LOFO", levels = GX), xl = factor("Individual LOFO", levels = c(comp, "Individual LOFO", "Group LOFO")))
lgg <- lg %>% mutate(gy = factor(grp_short[group], levels = levels(GL)))
mid <- lofo %>% group_by(gy) %>% summarise(n = n(), .groups = "drop") %>% left_join(lgg, by = "gy") %>%
  mutate(gx = factor("LOFO", levels = GX))
long$xl <- factor(as.character(long$xl), levels = levels(lofo$xl))
NS <- 8; NL <- 7.5                                             # pt at print size: numbers in the matrix / LOFO tiles
pA <- ggplot(long, aes(xl, y)) + geom_tile(aes(fill = rho), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", rho), colour = ifelse(abs(rho) > 0.6, "white", "black")), size = NS / .pt, family = "Arial") +
  scale_colour_identity() +
  geom_tile(data = lofo, fill = "grey92", colour = "white", linewidth = 0.3) +
  geom_text(data = lofo, aes(label = sprintf("%.3f", rho_observed)), size = NL / .pt, family = "Arial") +
  geom_blank(data = lofo %>% mutate(xl = factor("Group LOFO", levels = levels(xl)))) +
  geom_rect(data = mid, aes(xmin = 1.5, xmax = 2.5, ymin = 0.5, ymax = n + 0.5), inherit.aes = FALSE, fill = "grey80", colour = "white") +
  geom_text(data = mid, aes(x = 2, y = (n + 1) / 2, label = sprintf("%.3f", rho_observed)), inherit.aes = FALSE,
            size = NL / .pt, fontface = "bold", family = "Arial") +
  geom_vline(data = mid, aes(xintercept = 1.5), colour = "grey20", linewidth = 0.3) +   # Individual | Group LOFO
  facet_grid(gy ~ gx, scales = "free", space = "free", switch = "y") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "Spearman rho",
                       guide = guide_colourbar(title.position = "top", title.hjust = .5, barwidth = unit(50, "mm"), barheight = unit(3, "mm"))) +
  labs(x = NULL, y = NULL) + th +
  theme(text = element_text(family = "Arial", size = 8), axis.text = element_text(size = 8, colour = "black"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7.5), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), strip.placement = "outside", strip.text.x = element_blank(),
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 8), strip.background.y = element_blank(),
        panel.spacing = unit(0, "mm"), panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.3), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "top")
# group brackets over the feature names: a vertical line next to each group name and the group dividers carried across
gA <- ggplotGrob(pA + theme(axis.text.y = element_text(margin = margin(l = 3, r = 2))))
pos <- gA$layout[grepl("^panel", gA$layout$name), ]; ax <- gA$layout[grepl("^axis-l", gA$layout$name), ]
brk <- grid::segmentsGrob(x0 = c(0, 0, 0), x1 = c(0, 1, 1), y0 = c(0, 0, 1), y1 = c(1, 0, 1),
                          gp = grid::gpar(col = "grey20", lwd = 0.3 * .pt, lineend = "square"))
for (r in unique(pos$t)) gA <- gtable::gtable_add_grob(gA, brk, t = r, l = min(ax$l), r = min(pos$l) - 1, clip = "off",
                                                       name = paste0("bracket-", r))
save(gA, "S10_score_component_dependence", 7.0, 6.4)
write.table(long %>% select(component, x, rho), file.path(OUT, "S10_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- S05/S07: metagene of gene groups incl. the training classes (layout and colours of Fig. 1F) -------------------
win <- c(UTR5 = "around start", CDS = "30 nt before 1st stop", UTR3_first = "30 nt after 1st stop",
         UTR3_last = "24 nt before 2nd stop", region_after_stop = "30 nt after 2nd stop")
COLS <- c("Tier 1,2" = "#5e3c99", "Tier 3,4" = "#e66101", "Ultrastop" = "#AB0202", "non SCR" = "darkgrey",
          "Conserved SCR" = "#1b7837", "Ultrastop (expression-weighted)" = "#AB0202")
metagene_fig <- function(m, name, groups, ltys = NULL) {
  m <- m %>% filter(group %in% groups, window %in% names(win)) %>%
    mutate(region = factor(win[window], levels = win), group = factor(group, levels = groups))
  ns <- m %>% filter(window == "CDS") %>% distinct(group, n_transcripts)
  labs_n <- setNames(sprintf("%s (n = %s)", ns$group, formatC(ns$n_transcripts, format = "d", big.mark = ",")), ns$group)
  y3 <- max(m$density[m$window %in% c("UTR3_first", "UTR3_last", "region_after_stop")], na.rm = TRUE) * 1.05   # NA = position not covered
  panel <- function(r, legend = FALSE) {
    d <- m[m$region == r, ]
    p <- ggplot(d, aes(position, density, colour = group, linetype = group)) + geom_line(linewidth = 0.45, alpha = 0.9, na.rm = TRUE) +
      facet_wrap(~region) + scale_colour_manual(values = COLS[groups], labels = labs_n, drop = FALSE) +
      scale_linetype_manual(values = if (is.null(ltys)) setNames(rep("solid", length(groups)), groups) else ltys,
                            labels = labs_n, drop = FALSE) +
      labs(x = NULL, y = NULL, colour = NULL, linetype = NULL) + th + theme(legend.key.height = unit(2.8, "mm"))
    if (r %in% win[3:5]) p <- p + coord_cartesian(ylim = c(0, y3))
    if (legend) p + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
    else p + theme(legend.position = "none") }
  pl <- lapply(levels(m$region), panel)
  leg <- patchwork::wrap_elements(full = cowplot::get_legend(panel(levels(m$region)[1], TRUE)))
  p <- wrap_plots(pl, nrow = 1) / leg + plot_layout(heights = c(5, 0.6))
  p <- wrap_elements(full = p) + labs(tag = NULL) +
    plot_annotation(caption = "Position (nt) relative to the start codon, the first stop codon or the second in-frame stop codon",
                    theme = theme(plot.caption = element_text(size = FS, hjust = 0.5)))
  save(p, name, 7.0, 2.4)
  write.table(m, file.path(OUT, paste0(name, "_data.tsv")), sep = "\t", quote = FALSE, row.names = FALSE) }
mb <- rd("training_class_coverage/figure_data_S05_metagene.tsv")
metagene_fig(mb, "S05_metagene_gene_groups", c("Tier 1,2", "Tier 3,4", "Ultrastop", "non SCR", "Conserved SCR"))
fw <- file.path(RD, "training_class_metagene_weighted/figure_data_S07_metagene_weighted.tsv")
if (file.exists(fw)) metagene_fig(read.delim(fw, check.names = FALSE), "S07_metagene_training_genes",
                                  c("Conserved SCR", "Ultrastop", "Ultrastop (expression-weighted)"),
                                  c("Conserved SCR" = "solid", "Ultrastop" = "solid", "Ultrastop (expression-weighted)" = "22"))

# ---- S06: canonical CDS and extension coverage of the two training classes -----------------------------------
cv <- rd("training_class_coverage/figure_data_S06_coverage.tsv"); wt <- rd("training_class_coverage/S06_wilcoxon.tsv")
wt <- wt[grepl("^training", wt$gene_set), ]; stopifnot(nrow(wt) == 2)
stars <- function(p) ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < .05, "*", "n.s.")))
# colours of the original figure (readthrough_insects/R/Readthrough_project/*_coverage_conserved_vs_ultrastop.pdf)
FILL <- c("Ultrastop" = "#e3b3b3", "Conserved SCR" = "#b5d8b5"); BOX <- c("Ultrastop" = "#a83232", "Conserved SCR" = "#3a8a3a")
violin <- function(reg, ylab) {
  d <- cv %>% filter(region == reg) %>% mutate(class = factor(class, levels = names(FILL)))
  n0 <- sum(d$coverage <= 0); d <- d %>% filter(coverage > 0)
  nn <- table(cv$class[cv$region == reg]); xl <- sprintf("%s\n(n = %d)", names(FILL), nn[names(FILL)])
  w <- wt[wt$region == reg, ]; yt <- max(d$coverage) * 3
  ggplot(d, aes(class, coverage)) + geom_violin(aes(fill = class), colour = "grey25", linewidth = 0.3, scale = "width", width = 0.85) +
    geom_jitter(position = position_jitter(width = 0.12, seed = 20261204), size = 0.25, alpha = 0.35, colour = "black", stroke = 0) +
    geom_boxplot(aes(fill = paste0(class, "_box"), group = class), width = 0.18, outlier.shape = NA, linewidth = 0.3, colour = "black", alpha = 0.85) +
    scale_fill_manual(values = c(FILL, setNames(BOX, paste0(names(BOX), "_box"))), guide = "none") + scale_x_discrete(labels = xl) +
    scale_y_log10(labels = function(x) sprintf("%.0e", x), expand = expansion(mult = c(0.03, 0.08))) +
    annotate("segment", x = 1, xend = 2, y = yt, yend = yt, linewidth = 0.3) +
    annotate("text", x = 1.5, y = yt * 1.25, label = stars(w$wilcox_p), size = FS / .pt, vjust = 0) +
    labs(x = NULL, y = ylab, caption = if (n0) sprintf("%d genes with zero coverage not shown (log scale)", n0) else NULL) + th +
    theme(plot.caption = element_text(size = FS - 1)) }
pC <- (violin("Canonical CDS", "Mean canonical CDS coverage (log scale)") | violin("SCR extension", "Mean SCR extension coverage (log scale)")) +
  plot_annotation(tag_levels = "A")
save(pC, "S06_training_class_coverage", 5.2, 2.8)

# ---- S03: sensitivity to the exclusion of GSE99920 (A-E) --------------------------------------------------------
TEAL <- "#287D8E"; ORANGE <- "#D95F02"; TIERS <- c("Not predicted", "Tier 4", "Tier 3", "Tier 2", "Tier 1")
sc <- rd("with_vs_without_GSE99920/figure/compare_scores_with_vs_without.tsv") %>%
  mutate(final_score.with = coalesce(final_score.with, 0L), final_score.without = coalesce(final_score.without, 0L),
         tier.with = coalesce(tier.with, "Not predicted"), tier.without = coalesce(tier.without, "Not predicted"))
sm <- rd("with_vs_without_GSE99920/figure/compare_summary.tsv")
# A: overlap (two circles, numbers from compare_summary.tsv)
FA <- "Arial"; BS <- 8; TK <- 7; IN <- 6.2                     # pt at print size: titles 8, ticks 7, in-plot >= 6.2
ts <- theme_classic(base_size = BS, base_family = FA) +
  theme(axis.text = element_text(colour = "black", size = TK), axis.title = element_text(size = BS),
        axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        legend.text = element_text(size = TK), legend.title = element_text(size = TK), plot.margin = margin(4, 6, 2, 2))
pAv <- ggplot() + geom_circle(aes(x0 = c(-0.55, 0.55), y0 = 0, r = 1, fill = c("w", "wo")), alpha = 0.18, linewidth = 0.45) +
  scale_fill_manual(values = c(w = TEAL, wo = ORANGE), guide = "none") +
  annotate("text", x = c(-1, 0, 1), y = 0, label = format(c(sm$with_only, sm$both, sm$without_only), big.mark = ",", trim = TRUE), size = BS / .pt, family = FA) +
  annotate("text", x = c(-0.75, 0.75), y = 1.3, label = c("with\nGSE99920", "without\nGSE99920"), size = BS / .pt, lineheight = .9, family = FA) +
  coord_fixed(xlim = c(-1.65, 1.65), ylim = c(-1.1, 1.6), clip = "off") + theme_void(base_size = BS)
# B: score difference (without - with) over the union of predicted transcripts
dB <- rd("with_vs_without_GSE99920/figure/compare_B_score_difference.tsv") %>% mutate(bin = factor(bin, levels = bin))
pB <- ggplot(dB, aes(bin, pct)) + geom_col(fill = TEAL, width = 0.78) +
  geom_text(aes(label = signif(pct, 2)), vjust = -0.4, size = IN / .pt, family = FA) +
  scale_x_discrete(labels = function(x) sub("Exact", "0", sub(">= ?", "\u2265", sub("<= ?", "\u2264", x)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + labs(x = "Score difference (without \u2212 with)", y = "Transcripts (%)") +
  ts + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
# C: final score with vs without (bubble = number of transcripts; line = fit on transcripts predicted in both)
dC <- sc %>% count(final_score.with, final_score.without); sh <- sc %>% filter(final_score.with > 0, final_score.without > 0)
lab15 <- c("NP", 1:15); pos <- c(-0.7, 1:15)        # NP drawn apart from score 1 (display only)
dC <- dC %>% mutate(across(c(final_score.with, final_score.without), ~ ifelse(.x == 0, -0.7, .x)))
pCs <- ggplot(dC, aes(final_score.with, final_score.without)) + geom_abline(linetype = "dashed", colour = "grey55", linewidth = 0.35) +
  geom_point(aes(size = n), colour = TEAL, alpha = 0.8) +
  geom_smooth(data = sh, method = "lm", formula = y ~ x, se = FALSE, colour = ORANGE, linewidth = 0.6) +
  scale_size_area(max_size = 3.4, breaks = c(40, 80, 120), name = "Transcripts") +
  scale_x_continuous(breaks = pos, labels = lab15) + scale_y_continuous(breaks = pos, labels = lab15) +
  labs(x = "Final SCR score (with GSE99920)", y = "Final SCR score (without GSE99920)") + ts +
  theme(axis.text = element_text(size = 6.5), legend.position = "top", legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, -4, 0))
# D: tier transitions, % of the original tier (column)
dD <- sc %>% count(tier.with, tier.without) %>% complete(tier.with = TIERS, tier.without = TIERS, fill = list(n = 0)) %>%
  group_by(tier.with) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(both_np = tier.with == "Not predicted" & tier.without == "Not predicted",
         lab = ifelse(both_np, "", ifelse(n == 0, "0", sprintf("%d\n%.1f%%", n, pct))),
         ink = ifelse(!both_np & pct > 60, "white", "black"), pct = ifelse(both_np, NA, pct),
         tier.with = factor(tier.with, TIERS), tier.without = factor(tier.without, TIERS))
short <- c("NP", "Tier 4", "Tier 3", "Tier 2", "Tier 1")
pD <- ggplot(dD, aes(tier.with, tier.without, fill = pct)) + geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = lab, colour = ink), size = IN / .pt, lineheight = 0.95, family = FA) + scale_colour_identity() +
  scale_fill_gradient(low = "#F4F8F9", high = TEAL, limits = c(0, 100), na.value = "white", name = "% of original tier",
                      guide = guide_colourbar(barwidth = unit(24, "mm"), barheight = unit(2.2, "mm"))) +
  scale_x_discrete(labels = short, expand = c(0, 0)) + scale_y_discrete(labels = short, expand = c(0, 0)) +
  labs(x = "SCR tier (with GSE99920)", y = "SCR tier (without GSE99920)") + ts +
  theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0), axis.line = element_blank(), axis.ticks = element_blank())
# E: Spearman correlation of each classifier feature with vs without GSE99920, in two columns (highest first)
dE <- rd("with_vs_without_GSE99920/figure/compare_E_feature_spearman.tsv") %>% arrange(desc(spearman)) %>%
  mutate(half = factor(ifelse(row_number() <= ceiling(n() / 2), 1, 2)),
         label = gsub("^minus([0-9])", "minus \\1", gsub("_", " ", as.character(label))), label = paste0(toupper(substr(label, 1, 1)), substring(label, 2)),
         label = factor(label, levels = rev(label)))
x0 <- min(0.6, min(dE$spearman) - 0.04)
pE <- ggplot(dE, aes(spearman, label)) + geom_segment(aes(x = x0, xend = spearman, yend = label), colour = "grey78", linewidth = 0.35) +
  geom_point(colour = TEAL, size = 1.5) + geom_text(aes(label = sprintf("%.3f", spearman)), hjust = -0.3, size = IN / .pt, family = FA) +
  facet_wrap(~half, scales = "free_y") +
  scale_x_continuous(limits = c(x0, 1.08), breaks = seq(0.6, 1, 0.1), expand = c(0, 0)) +
  labs(x = "Feature Spearman rho (with vs without GSE99920)", y = NULL) + ts +
  theme(strip.text = element_blank(), strip.background = element_blank(), panel.spacing = unit(4, "mm"), axis.text.y = element_text(size = 6.5))
# assembly: two equal columns (A | B, C | D) and E across the full width; tags at fixed positions
W <- 7.0; H <- 8.7
cd <- cowplot::align_plots(pCs, pD, align = "h", axis = "tb")         # C and D: same top and bottom
put <- function(p, x, top, w, h) cowplot::draw_plot(p, x / W, 1 - (top + h) / H, w / W, h / H)
tag <- function(l, x, top) cowplot::draw_label(l, x / W + 0.004, 1 - top / H, hjust = 0, vjust = 1.1, size = 11, fontface = "bold", fontfamily = FA)
pS03 <- cowplot::ggdraw() +
  put(pAv, 0.2, 0.15, 3.1, 1.85) + put(pB, 3.6, 0.1, 3.4, 2.0) +
  put(cd[[1]], 0, 2.3, 3.45, 3.45) + put(cd[[2]], 3.6, 2.3, 3.4, 3.45) +
  put(pE, 0, 5.95, 7.0, 2.75) +
  tag("A", 0, 0) + tag("B", 3.55, 0) + tag("C", 0, 2.2) + tag("D", 3.55, 2.2) + tag("E", 0, 5.85)
save(pS03, "S03_without_GSE99920", W, H)

# check: the re-tabulated panel D equals the saved panel D table of the analysis script (counts per cell)
dsaved <- read.delim(file.path(RD, "with_vs_without_GSE99920/figure/compare_D_tier_transitions.tsv"), stringsAsFactors = FALSE)
ok <- if (all(c("tier.with", "tier.without", "n") %in% names(dsaved))) {
  k <- dsaved %>% filter(tier.with %in% TIERS) %>% select(tier.with, tier.without, n_saved = n) %>% mutate(n_saved = as.integer(n_saved))
  j <- dD %>% mutate(across(c(tier.with, tier.without), as.character)) %>% inner_join(k, by = c("tier.with", "tier.without"))
  all(j$n == j$n_saved) && nrow(j) >= 20 } else NA
cat("  panel D counts equal to the saved table:", ok, "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
