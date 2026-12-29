# Main Figure 6: SCR boosting (reporter protein output and mRNA abundance).
#   A: dual-luciferase Rluc stop/sense. Small points = wells; large points = one stop and one frameshift (FS) value per construct
#      pair, compared within experiments; exact paired Wilcoxon signed-rank test on log2 ratios (n = 8 construct pairs).
#   B: Rluc activity and reporter mRNA (RT-qPCR, normalised to co-transfected GFP), stop vs FS; the same test on log2 ratios of
#      n = 9 replicate pairs (3 construct pairs x 3 replicates) (15_boost_rtqpcr.R).
#   C: Rluc activity vs reporter mRNA per construct (mean +- SE of log2 ratios); Pearson r in panelC_correlations.tsv.
#   D: western blot, S2 cells: shipped image (7_figures/static/), lane and group labels redrawn as text.
# Usage (from SCR_insects_paper/): Rscript --vanilla 16_figure_boosting.R <T12_luciferase.tsv> <rtqpcr_dir (15_boost_rtqpcr.R)> <blot_dir> <out_dir>
a16 <- commandArgs(TRUE); stopifnot(length(a16) == 4)
T12 <- a16[1]; STATS <- file.path(a16[4], "stats")
source("5_experiments/14_boost_panelA_wells.R")                                       # G, NI, W, cols (panel A)
suppressPackageStartupMessages({ library(patchwork); library(ggrepel); library(ggh4x); library(png) })
inp <- a16[2]; out <- a16[4]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
name <- "Figure_boosting"
fs <- 8; tick <- 7; pt <- fs / .pt                                                     # text sizes (pt) at print size
code <- c(TAA = "UAA", TAAA = "FS", TAG = "UAG", TGA = "UGA")
th <- theme_classic(base_size = fs, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = tick), axis.title = element_text(size = fs),
        strip.text = element_text(size = fs, margin = margin(1.5, 0, 1.5, 0)), strip.background = element_rect(linewidth = 0.3),
        panel.spacing = unit(3, "pt"), plot.margin = margin(2, 2, 2, 2), legend.position = "none")
xlab3 <- scale_x_discrete(limits = c("none", "stop", "FS"), breaks = c("stop", "FS"), expand = expansion(add = c(0.62, 0.5)))
cellstrip <- strip_nested(background_x = elem_list_rect(fill = c("grey90", "white", "white", "white", "white", "white"), linewidth = 0.4),
                          text_x = elem_list_text(face = c("bold", "bold", "plain", "plain", "plain", "plain")), by_layer_x = FALSE)
nobox <- function(d, f = function(lo, hi) c(lo * 0.82, hi * 1.2)) d %>% group_by(across(any_of(c("cells", "assay")))) %>%
  summarise(lo = f(min(ratio), max(ratio))[1], hi = f(min(ratio), max(ratio))[2], .groups = "drop")   # grey box around no-insert points
# ---- A: Rluc stop / sense ---------------------------------------------------------------------------------------------
write.table(W %>% select(cells, g, condition_pair = pair, cat, stop_codon, experiment, Rluc, ratio),
            file.path(out, "panelA_wells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# A is tested per construct pair. Wells of one variant in one experiment are averaged
# (geometric mean), stop and FS are compared within experiments (experiments lacking either are dropped), then averaged per
# construct pair; paired Wilcoxon signed-rank test on one stop and one FS value per pair.
# Small points = all wells; large points joined by a line = the tested values. B keeps the per-replicate test.
MA <- G %>% group_by(cells, pair, experiment, cat) %>% summarise(v = mean(log2(ratio)), .groups = "drop") %>%
  group_by(cells, pair, experiment) %>% filter(n() == 2) %>% group_by(cells, pair, cat) %>% summarise(v = mean(v), .groups = "drop") %>%
  left_join(G %>% distinct(cells, pair, cat, codon, ATG_mutated), by = c("cells", "pair", "cat")) %>% mutate(ratio = 2^v, assay = "Rluc")
stopifnot(!anyDuplicated(MA[c("cells", "pair", "cat")]))
SA <- MA %>% select(cells, pair, cat, v) %>% pivot_wider(names_from = cat, values_from = v) %>% group_by(cells) %>%
  summarise(n_pairs = n(), n_stop_higher = sum(stop > FS), median_stop_over_FS = 2^median(stop - FS),
            p_wilcoxon_signed_rank = wilcox.test(stop - FS, exact = TRUE)$p.value, .groups = "drop") %>% mutate(assay = "Rluc")
write.table(MA %>% select(cells, pair, cat, codon, ATG_mutated, ratio), file.path(out, "panelA_construct_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(SA, file.path(out, "panelA_construct_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
GA <- mutate(G, assay = "Rluc"); NA_ <- mutate(NI, assay = "Rluc", cat = "none")
ratios_B <- read.csv(file.path(inp, "paired_replicate_ratios.csv"))$ratio            # one y axis for A and B, covering both
ylim_AB <- c(min(1/14, c(GA$ratio, NI$ratio, ratios_B) * 0.8), max(5.2, c(GA$ratio, NI$ratio, ratios_B) * 1.6))
ylab_n <- ylim_AB[2] / 1.25
NIb <- nobox(NI) %>% mutate(lo = pmax(lo, ylim_AB[1]), assay = "Rluc")
pA <- ggplot(GA, aes(cat, ratio)) + xlab3 + geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3) +
  geom_rect(data = NIb, aes(xmin = 0.72, xmax = 1.28, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
  geom_label(data = NIb, aes(x = 1, y = hi, label = "no\ninsert"), inherit.aes = FALSE, vjust = -0.1, size = pt, lineheight = 0.85,
             family = "Arial", fill = "white", border.colour = NA, label.padding = unit(0.5, "pt")) +
  geom_boxplot(data = MA, outlier.shape = NA, width = 0.6, linewidth = 0.25, colour = "grey30", fill = NA) +
  geom_point(aes(colour = codon, shape = ATG_mutated), position = position_jitter(width = 0.13, height = 0, seed = 1), size = 0.6, alpha = 0.4) +
  geom_line(data = MA, aes(group = pair), colour = "grey55", linewidth = 0.25) +
  geom_point(data = MA, aes(colour = codon, shape = ATG_mutated), size = 1.6) +
  geom_point(data = NA_, aes(colour = codon), size = 1, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_text(data = SA, aes(x = 2.5, y = ylab_n, label = sprintf("n = %d\np = %s", n_pairs, signif(p_wilcoxon_signed_rank, 2))),
            size = pt, lineheight = 0.9) +
  facet_nested(~ cells + assay, nest_line = FALSE, strip = cellstrip) +
  scale_colour_manual(values = cols, drop = FALSE) + scale_shape_manual(values = c(NO = 16, YES = 17)) +
  scale_y_continuous(trans = "log2", limits = ylim_AB, breaks = c(1/8, 1/4, 1/2, 1, 2), labels = c("1/8", "1/4", "1/2", "1", "2")) +
  labs(x = NULL, y = "Rluc, stop / sense ratio (log2 scale)") + th
# ---- B: Rluc protein and reporter mRNA (RT-qPCR)  -------------------------------------------------
R <- read.csv(file.path(inp, "paired_replicate_ratios.csv")) %>%
  mutate(cells = factor(cells, c("HEK293", "S2")), assay = factor(assay, c("Rluc protein", "mRNA (qPCR)"), c("Rluc protein", "mRNA")),
         cat = factor(cat, c("stop", "FS")), codon = factor(code[stop_codon], names(cols)))
G2 <- filter(R, symbol != "NO_INSERT"); N2 <- filter(R, symbol == "NO_INSERT")
T2 <- read.csv(file.path(inp, "test_stop_vs_FS_paired.csv")) %>%
  mutate(cells = factor(cells, levels(R$cells)), assay = factor(assay, c("Rluc protein", "mRNA (qPCR)"), c("Rluc protein", "mRNA")))
write.table(R, file.path(out, "panelB_replicate_ratios.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(T2, file.path(out, "panelB_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
N2b <- nobox(N2) %>% mutate(lo = pmax(lo, ylim_AB[1]))
pB <- ggplot(G2, aes(cat, ratio)) + xlab3 + geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3) +
  geom_rect(data = N2b, aes(xmin = 0.72, xmax = 1.28, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
  geom_label(data = N2b, aes(x = 1, y = hi, label = "no\ninsert"), inherit.aes = FALSE, vjust = -0.1, size = pt, lineheight = 0.85,
             family = "Arial", fill = "white", border.colour = NA, label.padding = unit(0.5, "pt")) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25, colour = "grey30", fill = NA) +
  geom_line(aes(group = pair_id), colour = "grey65", linewidth = 0.25) +
  geom_point(aes(colour = codon, shape = ATG_mutated), size = 1.3) +
  geom_point(data = mutate(N2, cat = "none"), aes(colour = codon), size = 1, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_text(data = T2, aes(x = 2.5, y = ylab_n, label = sprintf("n = %d\np = %s", n_pairs, signif(p_wilcoxon_signed_rank, 2))),
            size = pt, lineheight = 0.9) +
  facet_nested(~ cells + assay, nest_line = FALSE, strip = cellstrip) + scale_colour_manual(values = cols, breaks = names(cols)) + scale_shape_manual(values = c(NO = 16, YES = 17)) +
  scale_y_continuous(trans = "log2", limits = ylim_AB, breaks = c(1/8, 1/4, 1/2, 1, 2), labels = c("1/8", "1/4", "1/2", "1", "2")) +
  labs(x = NULL, y = "Stop / sense ratio (log2 scale)") + th + theme(panel.spacing = unit(c(3, 8, 3), "pt"))
# ---- C: Renilla vs reporter mRNA per construct ------------------------------------------------------------------------
C <- R %>% group_by(cells, symbol, construct, codon, ATG_mutated, assay) %>%
  summarise(m = mean(log2(ratio)), se = sd(log2(ratio)) / sqrt(n()), .groups = "drop") %>%
  pivot_wider(names_from = assay, values_from = c(m, se)) %>% rename(m_Rluc = `m_Rluc protein`, se_Rluc = `se_Rluc protein`) %>%
  mutate(ins = symbol != "NO_INSERT", lab = ifelse(ins, c(ADGF = "Adgf-A", yem = "yem")[symbol], ""))   # "" = repel obstacle
rr <- function(d) d %>% group_by(cells) %>% summarise(r = cor(m_mRNA, m_Rluc), p = cor.test(m_mRNA, m_Rluc)$p.value, .groups = "drop")
cr <- left_join(rr(C), rr(filter(C, ins)), by = "cells", suffix = c("_all", "_ins"))
write.table(C, file.path(out, "panelC_construct_means.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cr, file.path(out, "panelC_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
lim <- list(x = c(-2.25, 0.5), y = c(-3.35, 1.0))                 # one common 1:1 scale for both cell lines (covers all points +- SE)
stopifnot(with(C, min(m_mRNA - se_mRNA) > lim$x[1], max(m_mRNA + se_mRNA) < lim$x[2], min(m_Rluc - se_Rluc) > lim$y[1], max(m_Rluc + se_Rluc) < lim$y[2]))
# Layout of the published page (518 x 403 pt); positions in pt.
ni <- C %>% filter(!ins) %>% group_by(cells) %>% summarise(x = mean(range(m_mRNA)), y0 = max(min(m_Rluc) - 0.3, lim$y[1] + 0.2), y1 = max(m_Rluc) + 0.3, .groups = "drop")
# label centres as placed by the author (pt on the page), converted to data units of the two C panels (32.26 pt per unit)
LP <- tribble(~cells, ~symbol, ~ATG_mutated, ~cat, ~px, ~py,
  "HEK293","ADGF","NO","stop", 83.0,234.5,  "HEK293","ADGF","YES","stop",111.7,241.3,  "HEK293","ADGF","NO","FS",56.2,248.7,
  "HEK293","yem","NO","FS",78.5,265.0,      "HEK293","yem","NO","stop",110.2,266.5,    "HEK293","ADGF","YES","FS",81.5,281.0,
  "S2","ADGF","YES","stop",161.8,303.4,     "S2","ADGF","NO","stop",195.0,300.2,       "S2","yem","NO","stop",210.8,316.3,
  "S2","yem","NO","FS",178.7,327.3,         "S2","ADGF","NO","FS",208.0,332.4,         "S2","ADGF","YES","FS",152.7,343.4)
LB <- C %>% filter(ins) %>% mutate(cat = ifelse(codon == "FS", "FS", "stop"), cells = as.character(cells)) %>%
  inner_join(LP, by = c("cells", "symbol", "ATG_mutated", "cat")) %>%
  mutate(lx = lim$x[1] + (px - ifelse(cells == "HEK293", 39.5, 135.9)) / 32.26, ly = 1 - (py - 226.9) / 32.26, cells = factor(cells, levels(C$cells)))
stopifnot(nrow(LB) == 12)
pC <- ggplot(C, aes(m_mRNA, m_Rluc)) +
  geom_rect(data = ni, aes(xmin = x - 0.16, xmax = x + 0.16, ymin = y0, ymax = y1), inherit.aes = FALSE, fill = "grey88") +
  geom_text(data = ni, aes(x = pmax(x + 0.12, lim$x[1] + 0.47), y = pmax(y0 - 0.14, lim$y[1] + 0.085), label = "no insert"), inherit.aes = FALSE, size = 7 / .pt, family = "Arial") +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.25) + geom_abline(linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_segment(data = LB, aes(x = m_mRNA + 0.15 * (lx - m_mRNA), y = m_Rluc + 0.15 * (ly - m_Rluc), xend = m_mRNA + 0.65 * (lx - m_mRNA), yend = m_Rluc + 0.65 * (ly - m_Rluc)), linewidth = 0.2) +
  geom_errorbar(aes(ymin = m_Rluc - se_Rluc, ymax = m_Rluc + se_Rluc, colour = codon), width = 0, linewidth = 0.25) +
  geom_errorbar(aes(xmin = m_mRNA - se_mRNA, xmax = m_mRNA + se_mRNA, colour = codon), width = 0, linewidth = 0.25, orientation = "y") +
  geom_point(aes(colour = codon, shape = interaction(ins, ATG_mutated)), size = 1.5) +
  geom_text(data = LB, aes(lx, ly, label = lab), size = 7.7 / .pt, fontface = 3, family = "Arial") +
  scale_colour_manual(values = cols) + scale_shape_manual(values = c(FALSE.NO = 1, TRUE.NO = 16, FALSE.YES = 2, TRUE.YES = 17)) +
  scale_x_continuous(breaks = -2:0) + scale_y_continuous(breaks = -3:0) +
  facet_nested(~ cells, strip = strip_nested(background_x = elem_list_rect(fill = c("grey90", "white"), linewidth = 0.4))) +
  coord_cartesian(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") +
  labs(x = expression("reporter mRNA, log"[2] * " FC vs sense"), y = expression("Renilla, log"[2] * " FC vs sense")) +
  th + theme(axis.text = element_text(size = 7, colour = "black"))
# ---- D: western blot (unaltered raster; lane and group labels as text) -------------------------------------------------
blot <- setNames(file.path(a16[3], c("western_blot_Rluc.png", "western_blot_GFP.png")), c("Rluc", "GFP")); stopifnot(all(file.exists(blot)))
im <- lapply(blot, readPNG); wpx <- ncol(im$Rluc); gap <- 18
# ---- assembly at the author's positions (pt from the top left of a 518 x 403 pt page) ---------------------------------
library(grid)
W_pt <- 518; H_pt <- 403
X <- function(x) unit(x, "bigpts"); Y <- function(y) unit(H_pt - y, "bigpts")
txt <- function(label, x, y, size = 8.7, face = 1, hjust = 0.5, vjust = 0.5, rot = 0)
  grid.text(label, X(x), Y(y), hjust = hjust, vjust = vjust, rot = rot, gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face))
# place a ggplot so that its panels have exactly the given left edges, common width, top and height
place <- function(p, left, w, top, h) {
  g <- ggplotGrob(p); i <- grep("^panel", g$layout$name); pc <- sort(unique(g$layout$l[i])); pr <- unique(g$layout$t[i])
  stopifnot(length(pc) == length(left), length(pr) == 1)
  g$respect <- FALSE; g$widths[pc] <- X(rep(w, length(pc))); g$heights[pr] <- X(h)
  for (k in seq_along(pc)[-1]) { gap <- (pc[k - 1] + 1):(pc[k] - 1); g$widths[gap] <- X(c(left[k] - left[k - 1] - w, rep(0, length(gap) - 1))) }
  dx <- convertWidth(sum(g$widths[seq_len(pc[1] - 1)]), "bigpts", valueOnly = TRUE)
  dy <- convertHeight(sum(g$heights[seq_len(pr - 1)]), "bigpts", valueOnly = TRUE)
  pushViewport(viewport(x = X(left[1] - dx), y = Y(top - dy), width = sum(g$widths), height = sum(g$heights), just = c("left", "top")))
  grid.draw(g); popViewport()
}
lab_strip <- as_labeller(c(HEK293 = "HEK293", S2 = "S2", Rluc = "Rluc activity", "Rluc protein" = "Rluc activity", mRNA = "mRNA"))
thAB <- theme(axis.text.x = element_text(size = 10, colour = "black"), axis.text.y = element_text(size = 9, colour = "black"),
              axis.title.y = element_text(size = 10.3))
fAB <- facet_nested(~ cells + assay, nest_line = FALSE, strip = cellstrip, labeller = lab_strip)
pA <- pA + fAB + thAB + labs(y = "Stop / sense ratio (log2 scale)"); pB <- pB + fAB + thAB
legbox <- function(x0, x1, y0, y1) grid.rect(X(x0), Y(y0), X(x1 - x0), X(y1 - y0), just = c("left", "top"), gp = gpar(fill = NA, lwd = 1.2))
draw <- function() {
  grid.newpage()
  place(pA, c(36.3, 100.0), 61.3, 34.8, 142.9)
  place(pB, c(217.4, 279.1, 345.3, 406.9), 58.6, 34.8, 142.9)
  place(pC, c(39.5, 135.9), 88.7, 226.9, 140)
  legbox(237, 281.4, 226, 278)
  for (k in 1:4) { y <- c(234.6, 245.7, 256.8, 267.8)[k]; n <- c("UAA", "FS", "UAG", "UGA")[k]
    grid.points(X(247.3), Y(y), pch = 16, size = X(8), gp = gpar(col = cols[[n]])); txt(n, 255.5, y, 9.7, hjust = 0) }
  legbox(237, 286.6, 284.8, 329.5)
  txt("AUG mut", 242, 293, 9.7, hjust = 0); txt("NO", 255.5, 308.4, 9.7, hjust = 0); txt("YES", 255.5, 319.4, 9.7, hjust = 0)
  grid.points(X(247.3), Y(308.4), pch = 16, size = X(8)); grid.points(X(247.3), Y(319.4), pch = 17, size = X(8))
  grid.raster(im$Rluc, X(321), Y(279.7), X(176.4), X(46.6), just = c("left", "top"))
  grid.raster(im$GFP, X(321), Y(328.6), X(176.4), X(38), just = c("left", "top"))
  txt("Rluc", 317.7, 302, hjust = 1); txt("GFP", 317.7, 346.8, hjust = 1)
  lx <- c(336.8, 362.1, 387, 411.3, 436, 459.8, 484.1); lab <- c("CGA", "UAA", "UGA", "UAG", "CGA", "UGA", "UAAA")
  for (k in 1:7) txt(lab[k], lx[k], 276.2, hjust = 0, rot = 90)
  grid.segments(X(c(329, 428)), Y(242.8), X(c(412.4, 493)), Y(242.8), gp = gpar(lwd = 1))
  txt("no insert", 374.6, 232.7); txt("yem", 460.5, 232.7, face = 3); txt("S2 cells", 409.5, 217.2, face = 2)
  for (k in 1:4) txt(LETTERS[k], c(12.8, 189.5, 10.7, 303.3)[k], c(12.4, 12.4, 231, 231)[k], 10, face = 2)
}
for (x in c("pdf", "png")) {
  f <- file.path(out, paste0(name, ".", x))
  if (x == "pdf") cairo_pdf(f, width = W_pt / 72, height = H_pt / 72, family = "Arial") else
    png(f, width = W_pt / 72, height = H_pt / 72, units = "in", res = 300, type = "cairo")
  draw(); invisible(dev.off())
}
writeLines(capture.output(sessionInfo()), file.path(out, paste0(name, "_sessionInfo.txt")))
