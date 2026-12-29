# Figure 2 in the EXACT published layout: the user's final Illustrator page
# (docs/manuscript/figures_original/figure2_another_colors_version6_in_a4_frame.pdf = preprint Figure 2) is the base;
# data-driven artwork is redrawn from a run's panel objects (fig2_panels.R) at the positions/styles measured in the
# reference (inkscape SVG + object query). Page 851.13 x 698.89 pt. See reference_layout_helpers.R.
#
# Usage: Rscript --vanilla workflow/figures/fig2_reference_layout.R <fig2 panels dir> <out.pdf>
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
source("7_figures/main/reference_layout_helpers.R")
# Revision fixes (FIG_REVISION_FIXES=1; user approval 2026-12-04, paper/qc/figure_audit_r1.md). Default off, so the
# faithful/published-layout outputs stay byte-identical; with the switch on, outputs must get NEW file names.
REV <- Sys.getenv("FIG_REVISION_FIXES") == "1"

suppressPackageStartupMessages({ library(ggsignif); library(ggseqlogo) })
args <- commandArgs(TRUE); stopifnot(length(args) >= 2)
P <- readRDS(file.path(args[1], "fig2_panels.rds")); out <- args[2]
REF <- "7_figures/static/bases/Figure2_base.pdf"   # clean static base (no data content); see 7_figures/static/README.md
page_setup(1134.8387 * 0.75, 931.85333 * 0.75)

# ---------------- A: stop codon usage (facets 1st / 2nd stop) ----------------
# plot areas x 25.09-116.70, y 22.59-50.05 and 52.08-79.54; tier bands 69.8 % opacity; bars outline 0.181;
# y labels Arial 5.36 right-aligned at x 22.06 (no tick marks drawn in the reference); baseline = break + 1.9
panel_A <- function() {
  b <- ggplot_build(P$A); rs <- list(c(25.09, 116.70, 22.59, 50.05), c(25.09, 116.70, 52.08, 79.54))
  for (pn in 1:2) { r <- rs[[pn]]; mask(r[1] + 0.1, r[2], r[3], r[4] - 0.1); mask(14.5, 24.95, r[3] - 3.5, r[4] + 1.2) }   # all masks first
  for (pn in 1:2) {
    r <- rs[[pn]]; m <- panel_map(b, pn, r)
    clip_to(m)
    bands <- do.call(rbind, lapply(1:5, function(i) layer_in(b, i, pn)[, c("xmin", "xmax", "fill")]))
    for (i in seq_len(nrow(bands))) rect_pt(m$X(bands$xmin[i]), r[3], m$X(bands$xmax[i]) - m$X(bands$xmin[i]), r[4] - r[3],
                                            fill = ifelse(bands$fill[i] == "grey90", "#e5e5e5", bands$fill[i]), alpha = 0.698)
    draw_rects(layer_in(b, 6, pn), m, 0.181, fill = NULL)
    popViewport()
    draw_y_axis(m, tick = 1.69, tick_pt = 0.657, gap = 1.34, size = 5.36, base_off = 1.9)
  }
}

# ---------------- G: deviation from shuffled expectation (facets CDS / extension) ----------------
panel_G <- function() {
  b <- ggplot_build(P$G); rs <- list(c(39.16, 81.37, 245.23, 300.12), c(82.99, 125.20, 245.23, 300.12))
  for (pn in 1:2) mask(rs[[pn]][1] + 0.1, rs[[pn]][2], rs[[pn]][3], rs[[pn]][4] - 0.3); mask(27.5, 38.85, 243, 302)
  for (pn in 1:2) { m <- panel_map(b, pn, rs[[pn]]); clip_to(m); draw_rects(layer_in(b, 1, pn), m, 0, col = NA); popViewport()
    if (pn == 1) draw_y_axis(m, tick = 1.4, tick_pt = 0.546, gap = 1.37, size = 6, base_off = 2.15) }
}

# ---------------- K: % genes with conserved RNA structures (bars, Fisher brackets, count boxes) ----------------
# count labels sit in white boxes (outline #231f20, ~0.3 pt) placed by hand at the bar tops in the reference; their
# offsets from the bar top (per bar) are kept: +1.90 / +2.30 / +3.79 / +1.65 / -4.37 pt.
panel_K <- function() {
  b <- ggplot_build(P$K); r <- c(303.0, 348.06, 314.85, 383.52); m <- panel_map(b, 1, r)
  mask(303.35, 352, 309.5, 383.2); mask(293.9, 302.6, 312, 386)   # keeps the axis title
  clip_to(m); bars <- layer_in(b, 1, 1); draw_rects(bars, m, 0, col = NA); popViewport()
  for (i in 2:5) draw_signif(layer_in(b, i, 1), m, 0.356, 5.088, 0.45)
  off <- c(1.90, 2.30, 3.79, 1.65, -4.37); lab <- layer_in(b, 6, 1); lab <- lab[order(lab$x), ]
  prev <- NULL
  for (i in seq_len(nrow(lab))) { xc <- m$X(lab$x[i]); top <- m$Y(lab$y[i]) + off[i]; wd <- arial_width(lab$label[i], 6.5) + 1.6
    if (!is.null(prev) && xc - wd / 2 < prev[2] && top < prev[3] + 7.5 && top + 7.5 > prev[3]) top <- prev[3] + 7.5 + 0.6   # avoid overlap: move below
    rect_pt(xc - wd / 2, top, wd, 7.5, fill = "white", col = "#231f20", lwd_pt = 0.31); text_pt(lab$label[i], xc, top + 5.95, 6.5, hjust = 0.5)
    prev <- c(xc - wd / 2, xc + wd / 2, top) }
  draw_y_axis(m, tick = 1.81, tick_pt = 0.645, gap = 0.38, size = 6.108, base_off = 2.3)
}

# ---------------- E / F / H: violins + boxes + Wilcoxon brackets (facets canonical / extension) ----------------
# Brackets: x ends, stacking order and spacing come from ggsignif (Wilcoxon of THIS run; spacing = step 0.1 of the y
# range, i.e. a constant number of pt). Measured in the reference (2026-12-02, inkscape --query-all + pdftotext -bbox):
#   - the whole bracket stack was moved down in Illustrator by a constant per facet: E 3.49 / 3.85 pt, F 0.84 / 0.84,
#     H 0.85 / 0.85 (spacing unchanged: E 3.22, F 3.06, H 3.00 pt) -> applied here as a fixed layout offset (br_off);
#   - labels are Arial E 3.17 / F 3.27 / H 3.22 pt (from glyph advance widths), centred on the bracket; the baseline lies 0.22 em BELOW the line
#     for stars (the asterisk glyph sits high, so it ends ~0.8 pt above the line) and on the line for "NS.".
#   The previous version drew 3.6 pt labels with the baseline 0.45 pt above the line: stars touched the next bracket / the strip.
#   Safety rule for other data: if the top label would rise above the plot area, the stack is moved down to fit.
draw_signif_ref <- function(d, m, lwd_pt, size, off) {
  hz <- d[d$y == d$yend, ]; if (!nrow(hz)) return(invisible())
  top <- min(m$Y(hz$y)) + off - 0.72 * size                           # glyph top of the highest label
  off <- off + max(0, m$r[3] + 0.2 - top)
  for (i in seq_len(nrow(d))) line_pt(m$X(c(d$x[i], d$xend[i])), m$Y(c(d$y[i], d$yend[i])) + off, lwd_pt, lineend = "round")
  for (g in unique(hz$group)) { e <- hz[hz$group == g, ][1, ]; lab <- as.character(e$annotation)
    text_pt(lab, m$X(mean(c(e$x, e$xend))), m$Y(e$y) + off + if (grepl("^\\*+$", lab)) 0.22 * size else 0, size, hjust = 0.5) } }
# per panel: plot-area rectangles, line widths (outline/bracket, box, median), tick and label geometry, as measured.
violin_facets <- function(p, rects, lw, label_size, tick, tick_pt, gap, base_off, log10_labels = FALSE, label_mask_left = 140.2,
                          br_off = c(0, 0), star_size = 3.9) {
  b <- ggplot_build(p)
  for (pn in seq_along(rects)) { r <- rects[[pn]]; mask(r[1] + 0.3, r[2] + 0.3, r[3] + 0.2, r[4] - 0.3) }
  r1 <- rects[[1]]; mask(label_mask_left, r1[1] - 0.3, r1[3] - 1, r1[4] + 2.5)   # stops before the rotated axis title
  for (pn in seq_along(rects)) {
    m <- panel_map(b, pn, rects[[pn]]); clip_to(m)
    draw_violins(layer_in(b, 1, pn), m, lw[1], fill_alpha = 0.6)
    draw_boxes(layer_in(b, 2, pn), m, lw[2], lw[3], fill = if (lw[4] > 0) "data" else NA, fill_alpha = lw[4])
    popViewport()
    draw_signif_ref(layer_in(b, 3, pn), m, lw[1], if (REV) max(star_size, 5) else star_size, br_off[pn])   # REV: audit 1 (bracket spacing ~3 pt limits the size)
    if (pn == 1) {
      if (!log10_labels) draw_y_axis(m, tick, tick_pt, gap, label_size, base_off)
      else { br <- m$pp$y$breaks; br <- br[!is.na(br)]
        for (v in br) { yy <- m$Y(v); if (yy < m$r[3] - 0.5 || yy > m$r[4] + 0.5) next
          line_pt(c(m$r[1] - tick, m$r[1]), c(yy, yy), tick_pt, col = "#333333", lineend = "butt")
          xr <- m$r[1] - tick - gap; text_pt(v, xr, yy + base_off - 2.55, 3.53, hjust = 1)
          text_pt("10", xr - arial_width(v, 3.53) - 0.05, yy + base_off, 5.135, hjust = 1) } }
    }
  }
}
panel_E <- function() violin_facets(P$E, list(c(152.63, 212.79, 114.98, 164.59), c(215.66, 275.82, 114.98, 164.59)),
                                    lw = c(0.308, 0.493, 0.983, 0.902), label_size = 5.135, tick = 1.43, tick_pt = 0.559, gap = 0.37, base_off = 1.85, log10_labels = TRUE, label_mask_left = 142.9,
                                    br_off = c(3.49, 3.85), star_size = 3.17)
panel_F <- function() violin_facets(P$F, list(c(152.75, 213.44, 182.04, 229.72), c(216.40, 277.09, 182.04, 229.72)),
                                    lw = c(0.318, 0.509, 1.015, 0.902), label_size = 5.949, tick = 1.48, tick_pt = 0.577, gap = 1.2, base_off = 2.1, label_mask_left = 140.45,
                                    br_off = c(0.84, 0.84), star_size = 3.27)
panel_H <- function() violin_facets(P$H, list(c(153.13, 213.65, 247.01, 300.87), c(216.57, 277.09, 247.01, 300.87)),
                                    lw = c(0.313, 0.500, 0.999, 0), label_size = 6, tick = 1.46, tick_pt = 0.568, gap = 0.96, base_off = 2.15, label_mask_left = 142.2,
                                    br_off = c(0.85, 0.85), star_size = 3.22)

# ---------------- I / J / L: line profiles ----------------
# I and L legends lie inside the plot areas in the reference; they are re-stamped on top from the reference itself
# (config/figure2_layout/legend_I.pdf, legend_L.pdf, made with extract_reference_objects.py).
line_facets <- function(p, rects, lwd_pt, alpha, label_left, tick, tick_pt, gap, base_off, vline_pt = NA) {
  b <- ggplot_build(p)
  for (r in rects) mask(r[1] + 0.3, r[2] + 0.3, r[3] + 0.2, r[4] - 0.3)
  mask(label_left, rects[[1]][1] - 0.3, rects[[1]][3] - 1, rects[[1]][4] + 2.5)
  for (pn in seq_along(rects)) {
    m <- panel_map(b, pn, rects[[pn]]); clip_to(m)
    draw_lines(layer_in(b, 1, pn), m, lwd_pt, alpha)
    if (!is.na(vline_pt)) { v <- layer_in(b, 2, pn); for (xi in v$xintercept) line_pt(rep(m$X(xi), 2), c(m$r[3], m$r[4]), vline_pt, col = "#8b0000", lineend = "butt", lty = 2) }
    popViewport()
    if (pn == 1) draw_y_axis(m, tick, tick_pt, gap, 6, base_off)
  }
}
panel_I <- function() line_facets(P$I, list(c(28.19, 78.90, 326.11, 379.29), c(81.71, 132.42, 326.11, 379.29)), 0.898, 1, 18.2, 1.4, 0.545, 0, 2.1)
panel_J <- function() line_facets(P$J, list(c(153.47, 213.66, 326.39, 379.28), c(216.43, 276.62, 326.39, 379.28)), 0.475, 0.8, 143.5, 1.38, 0.539, -0.2, 2.1)
panel_L <- function() line_facets(P$L, list(c(368.68, 443.24, 318.05, 383.23)), 0.439, 1, 361.0, 1.03, 0.4, 0.55, 2.1, vline_pt = 0.221)

# ---------------- D: sequence logos (5 rows: tier1-4, nSCR; before / after the stop) ----------------
panel_D <- function() {
  rows <- c("tier1", "tier2", "tier3", "tier4", "non\nSCR")
  sides <- list(list(p = P$D_before, x = c(37.215, 79.04), y0 = 112.03, h = 15.05, step = 23.95),
                list(p = P$D_after, x = c(82.44, 124.42), y0 = 112.25, h = 15.11, step = 24.04))
  for (sd in sides) for (i in seq_along(rows)) {
    r <- c(sd$x, sd$y0 + (i - 1) * sd$step, sd$y0 + (i - 1) * sd$step + sd$h); mask(r[1] + 0.25, r[2], r[3] - 0.3, r[4] - 0.25) }
  for (sd in sides) for (i in seq_along(rows)) {
    if (is.null(sd$p[[rows[i]]])) next
    r <- c(sd$x, sd$y0 + (i - 1) * sd$step, sd$y0 + (i - 1) * sd$step + sd$h)
    b <- ggplot_build(sd$p[[rows[i]]]); m <- panel_map(b, 1, r); d <- b$data[[1]]; clip_to(m)
    for (g in unique(d$group)) { e <- d[d$group == g, ]
      grid.polygon(m$X(e$x), H - m$Y(e$y), default.units = "native", gp = gpar(fill = e$fill[1], col = NA)) }
    popViewport()
  }
}

# ---------------- B: stop codon context heatmaps (rows TAA/TAG/TGA x positions -3..6) ----------------
# facet plot areas 18.77 x 18.87 pt; origins measured 2026-12-02 from the 18 facet background objects of the reference
# (inkscape --query-all): columns every 20.743 pt from x 153.35, rows every 20.85 pt from y 31.32. (The earlier values,
# 20.85 / 20.95 pt, drifted up to 0.7 pt: tiles and boxes were off the reference grid and the left edges of the
# published boxes showed through the masks as an extra vertical line.)
# Two kinds of marks, as in the original code (final_paper_figures.Rmd l.1917-2010):
#   - consensus bias (geom_tile 0.9 x 0.9, border = tile colour darkened 50 %, 0.248 pt): nucleotide significantly
#     enriched/depleted vs 25 % for all 3 stops (binomial, FDR < 0.05 per stop, same direction), per tier;
#   - progressive change across tiers (geom_rect "trend_rect", black 0.354 pt, from tier1 to nSCR cell edges): the 5
#     (stop, position, nucleotide) rows with the largest |slope| of a binomial GLM over tiers among FDR < 1e-3.
#     Drawn from this run's statistics (layer 3 = sig_trend rows), one rectangle per row, without clipping.
# In the reference the boxes measure 18.04 x 4.49 pt between stroke centres = exactly 5 x 1 cells, as drawn here.
panel_B <- function() {
  b <- ggplot_build(P$B); lay <- b$layout$layout
  XC <- 153.35 + 20.743 * (0:5); YR <- 31.32 + 20.85 * (0:2)                                    # measured facet origins
  for (i in seq_len(nrow(lay))) { x0 <- XC[lay$COL[i]]; y0 <- YR[lay$ROW[i]]; mask(x0 - 0.4, x0 + 18.77 + 0.4, y0 - 0.3, y0 + 18.87 + 0.1) }
  for (i in seq_len(nrow(lay))) {
    pn <- as.integer(lay$PANEL[i]); x0 <- XC[lay$COL[i]]; y0 <- YR[lay$ROW[i]]
    m <- panel_map(b, pn, c(x0, x0 + 18.77, y0, y0 + 18.87)); clip_to(m)
    t1 <- layer_in(b, 1, pn); for (j in seq_len(nrow(t1))) rect_pt(m$X(t1$xmin[j]), m$Y(t1$ymax[j]), m$X(t1$xmax[j]) - m$X(t1$xmin[j]), m$Y(t1$ymin[j]) - m$Y(t1$ymax[j]), fill = t1$fill[j], col = NA)
    t2 <- layer_in(b, 2, pn); for (j in seq_len(nrow(t2))) rect_pt(m$X(t2$xmin[j]), m$Y(t2$ymax[j]), m$X(t2$xmax[j]) - m$X(t2$xmin[j]), m$Y(t2$ymin[j]) - m$Y(t2$ymax[j]), fill = NA, col = t2$colour[j], lwd_pt = 0.248)
    popViewport()
    t3 <- layer_in(b, 3, pn)                                   # trend: one box spanning all tiers of the row (original trend_rect)
    if (nrow(t3)) for (yy in unique(t3$y)) { e <- t3[t3$y == yy, ]
      rect_pt(m$X(min(e$xmin)), m$Y(max(e$ymax)), m$X(max(e$xmax)) - m$X(min(e$xmin)), m$Y(min(e$ymin)) - m$Y(max(e$ymax)), fill = NA, col = "black", lwd_pt = 0.354) }
  }
}

# ---------------- C: amino acid composition (observed vs shuffled) + log2FC column ----------------
# composition facets: x 297.87-347.0 (CDS) and 349.2-398.6 (extension), y 38.7-291.37; shuffled bars = tier colour at
# 50 % opacity + #666666 0.541 outline; SD bars tier colour 0.541; observed circles 1.9 pt, black 0.237 outline.
# log2FC column: plot area x 401.75-433.4, y 37.7-290.63; tiles 80 % of the cell, Fisher-significant tiles bordered
# 0.189 pt; trend triangles (black, 3.9 pt) at x 435.6: up = enriched in top tiers (negative slope over tiers 1..n).
# Colour scale = original (Rmd l.2665-2676): gradientn #4575b4 / #D9E9FA / white / #fee0d2 / #d73027 at
# rescale(c(-1, -0.25, 0, 0.25, 1)) of FIXED limits c(-1.14, 1) (so white sits at -0.07), no transformation; legend =
# the reference's own (stamped). Verified 2026-12-02: all 100 tile colours sampled from the reference render equal the
# colours computed here (RGB distance 0). Visible differences vs the published column are NOT colour differences: in
# the published figure four pairs of rows of the log2FC column are swapped relative to their labels (F<->I, K<->L,
# M<->V, N<->Y; adjacent dendrogram leaves; OQ57). Only deviation: out-of-limit values are squished to the end colour
# (original default = censor -> grey NA tile; no value is out of limits in the v1 data, so v1 is unaffected).
panel_C <- function() {
  b <- ggplot_build(P$C_comp); rs <- list(c(297.87, 347.0, 38.7, 291.37), c(349.2, 398.6, 38.7, 291.37))
  for (r in rs) mask(r[1] + 0.3, r[2] + 0.3, r[3], r[4] - 0.3)
  for (pn in 1:2) {
    m <- panel_map(b, pn, rs[[pn]]); clip_to(m)
    for (gx in c(5, 10)) line_pt(rep(m$X(gx), 2), c(m$r[3], m$r[4]), 0.15, col = "#afafaf", lineend = "butt")   # grid lines added in Illustrator
    bars <- layer_in(b, 1, pn)
    for (i in seq_len(nrow(bars))) rect_pt(m$X(bars$xmin[i]), m$Y(bars$ymax[i]), m$X(bars$xmax[i]) - m$X(bars$xmin[i]), m$Y(bars$ymin[i]) - m$Y(bars$ymax[i]),
                                           fill = scales::alpha(bars$fill[i], 0.5), col = "#666666", lwd_pt = 0.541)
    eb <- layer_in(b, 2, pn)
    for (i in seq_len(nrow(eb))) { yy <- m$Y(eb$y[i]); line_pt(m$X(c(eb$xmin[i], eb$xmax[i])), c(yy, yy), 0.541, col = eb$colour[i], lineend = "butt")
      for (xx in c(eb$xmin[i], eb$xmax[i])) line_pt(rep(m$X(xx), 2), c(yy - 0.375, yy + 0.375), 0.541, col = eb$colour[i], lineend = "butt") }
    pt <- layer_in(b, 3, pn)
    grid.circle(m$X(pt$x), H - m$Y(pt$y), r = 0.83, default.units = "native", gp = gpar(fill = pt$fill, col = "black", lwd = LW(0.237)))
    popViewport()
  }
  # amino-acid labels with disorder marks (Illustrator in the reference): order-promoting residues in a grey circle
  # (white letter), disorder-promoting residues boxed, ambiguous ones plain - redrawn so they follow the row order
  ORDER_PROM <- c("W", "C", "F", "I", "Y", "V", "L", "N"); DISORDER_PROM <- c("A", "R", "G", "Q", "S", "P", "E", "K")
  mc <- panel_map(b, 1, rs[[1]]); lvC <- levels(P$C_comp$data$aa)
  mask(284.0, 296.3, 37.0, 292.0)
  for (i in seq_along(lvC)) { aa <- lvC[i]; yc <- mc$Y(i)
    if (aa %in% ORDER_PROM) grid.circle(292.31, H - yc, r = 4.52, default.units = "native", gp = gpar(fill = "#808285", col = NA))
    if (aa %in% DISORDER_PROM) rect_pt(292.36 - 3.995, yc - 3.995, 7.99, 7.99, fill = NA, col = "black", lwd_pt = 0.5)
    text_pt(aa, 292.4, yc + 2.1, 8, hjust = 0.5, col = if (aa %in% ORDER_PROM) "white" else "black") }
  b2 <- ggplot_build(P$C_log2fc); r <- c(401.75, 433.4, 37.7, 290.63); m <- panel_map(b2, 1, r)
  mask(r[1] + 0.2, 438.5, r[3], r[4] - 0.3)
  tl <- layer_in(b2, 1, 1)
  for (i in seq_len(nrow(tl))) rect_pt(m$X(tl$xmin[i]), m$Y(tl$ymax[i]), m$X(tl$xmax[i]) - m$X(tl$xmin[i]), m$Y(tl$ymin[i]) - m$Y(tl$ymax[i]),
                                       fill = tl$fill[i], col = if (isTRUE(!is.na(tl$colour[i]))) "black" else NA, lwd_pt = 0.189)
  tr <- read.delim(file.path(args[1], "fig2C_log2FC_trend.tsv")); lv <- levels(P$C_log2fc$data$aa)
  for (i in seq_len(nrow(tr))) if (tr$trend_symbol[i] %in% c("up", "down")) {
    yy <- m$Y(match(tr$aa[i], lv)); up <- tr$trend_symbol[i] == "down"        # negative slope over tiers = enriched in top tiers = upward
    xs <- c(433.63, 437.54, 435.585); ys <- if (up) c(yy + 1.7, yy + 1.7, yy - 1.7) else c(yy - 1.7, yy - 1.7, yy + 1.7)
    grid.polygon(xs, H - ys, default.units = "native", gp = gpar(fill = "black", col = NA)) }
}

draw_all <- function() { panel_A(); panel_G(); panel_K(); panel_E(); panel_F(); panel_H(); panel_I(); panel_J(); panel_L(); panel_D(); panel_B(); panel_C() }
render_overlay(draw_all, REF, out, extra_stamps = c(file.path(WP, "config/figure2_layout/legend_I.pdf"), file.path(WP, "config/figure2_layout/legend_L.pdf")),
               overlay_only = nzchar(Sys.getenv("OVERLAY_ONLY")))
cat("wrote", out, "\n")
