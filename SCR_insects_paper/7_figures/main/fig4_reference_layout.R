# Figure 4 (paper Fig. 4 = user file figure5_v5.pdf) in the EXACT published layout: the user's Illustrator page is the
# base; tier-dependent data artwork is redrawn at measured positions/styles (see reference_layout_helpers.R).
# Panel F (tissues) and the tier-independent parts are left untouched.
#
# Usage: Rscript --vanilla workflow/figures/fig4_reference_layout.R <fig4 panels dir> <out.pdf>
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
source("7_figures/main/reference_layout_helpers.R")
args <- commandArgs(TRUE); stopifnot(length(args) >= 2); dd <- args[1]; out <- args[2]
P <- readRDS(file.path(dd, "fig4_panels.rds"))$panels
REF <- "7_figures/static/bases/Figure4_base.pdf"   # clean static base (no data content); see 7_figures/static/README.md
page_setup(595.276, 841.89)
rd <- function(f) read.delim(file.path(dd, f), stringsAsFactors = FALSE)
GREEN <- "#1d700f"

# ---------------- A left: N genes with SCR peptides by evidence class (log scale), counts above bars ----------------
# y: 1 / 10 / 100 at 170.70 / 134.94 / 99.19 pt; groups every 18.97 pt; conserved bar x 120.65, non-conserved 127.77 (+18.97 k)
panel_A_left <- function() {
  A <- rd("fig4A_counts.tsv"); lv <- c("Ribo&Prot Stop+", "Ribo&Prot Stop-", "Prot Stop+", "Prot Stop-")
  Yl <- function(v) 170.70 - log10(pmax(v, 1)) * 35.755
  mask(116.25, 195.6, 89.0, 170.45)                      # incl. value labels above the tallest bar
  for (g in seq_along(lv)) for (cons in c("Conserved", "Non-conserved")) {
    n <- A$n_proteins[A$x_group == lv[g] & A$jungreis_detected == cons]; n <- if (length(n)) n else 0
    x0 <- (if (cons == "Conserved") 120.65 else 127.77) + (g - 1) * 18.97
    if (n > 0) { top <- Yl(n); rect_pt(x0, top, 6.17, 170.70 - top, fill = if (cons == "Conserved") GREEN else "#b3b3b3", col = NA)
      text_pt(n, x0 + 3.085, top - 1.59, 7, hjust = 0.5) }
  }
}

# ---------------- A right: N spectra per gene (violins, log scale; ggplot_build of the original plot) ----------------
panel_A_right <- function() {
  b <- ggplot_build(P$A_spectra); r <- c(224.34, 304.29, 103.39, 173.75); m <- panel_map(b, 1, r)
  mask(r[1] + 0.2, r[2], r[3], r[4] - 0.3); mask(209.9, 224.0, 100, 176)
  # layout fix 2026-12-09: the base's "Conserved" legend (frame cut by the panel mask, text doubled by legend_A) is
  # replaced by a closed frame + legend_A moved up LEG_A_DY pt (the tallest violin tip reaches y 112 pt inside the old
  # frame); the base y-axis title is redrawn 2.6 pt further left (the "500" label touched it)
  mask(256.9, 304.6, 87.3, 122.0); mask(201.2, 209.9, 95.5, 178.0)
  text_rot90 <- function(s, x_base, y_mid, size) grid.text(s, x_base, H - y_mid, rot = 90, just = c(0.5, 0), default.units = "native",
                                                           gp = gpar(fontfamily = "Arial", fontsize = K * size))
  text_rot90("N spectra per gene", 208.55 - 2.6, 137.0, 9.7)
  clip_to(m)
  v <- layer_in(b, 1, 1)
  for (g in unique(v$group)) { e <- v[v$group == g, ]; e <- e[order(e$y), ]; hw <- e$violinwidth * (e$xmax - e$xmin) / 2
    cons <- e$fill[1] == "black"
    grid.polygon(m$X(c(e$x - hw, rev(e$x + hw))), H - m$Y(c(e$y, rev(e$y))), default.units = "native",
                 gp = gpar(fill = if (cons) GREEN else scales::alpha("#e5e5e5", 0.5), col = if (cons) "black" else "#7f7f7f", lwd = LW(0.636))) }
  pt <- layer_in(b, 2, 1)
  for (i in seq_len(nrow(pt))) grid.circle(m$X(pt$x[i]), H - m$Y(pt$y[i]), r = 1.26, default.units = "native",
                                           gp = gpar(fill = "white", col = if (pt$colour[i] == "black") "black" else "#7f7f7f", lwd = LW(0.423)))
  popViewport()
  draw_y_axis(m, tick = 1.63, tick_pt = 0.636, gap = 2.3, size = 7, base_off = 2.45, col = "black")
  rect_pt(257.58, 87.96 - LEG_A_DY, 303.78 - 257.58, 121.26 - 87.96, col = "black", lwd_pt = 0.45)   # legend frame (base position - LEG_A_DY)
}
LEG_A_DY <- 10.6

# ---------------- B: % genes with peptides per tier (stacked conserved / non-conserved), facets CDS / extension ----------------
# tier columns behind the bars (Illustrator: tier1 60 %, others 50 % opacity) are redrawn; labels Arial 6.04: centred in
# the segment when it is >= 6 pt tall, otherwise just above the stack.
panel_B <- function() {
  b <- ggplot_build(P$B)
  rects <- list(c(334.48, 419.61, 104.36, 184.34), c(432.09, 517.15, 103.45, 184.34))
  band_x <- list(c(335.81, 351.96, 368.55, 385.0, 401.44, 417.88), c(433.33, 449.48, 466.07, 482.52, 498.96, 515.40))
  band_y <- list(c(100.44, 181.18), c(100.85, 181.59))
  cols <- c("#5e3c99", "#b2abd2", "#fdb863", "#e07912", "#a7a9ac"); alp <- c(0.6, 0.5, 0.5, 0.5, 0.5)
  for (pn in 1:2) { r <- rects[[pn]]; mask(r[1], r[2] + 0.3, 100.4, r[4] - 0.42) }   # below the strip boxes
  mask(318.0, 333.6, 100, 187); mask(419.9, 431.2, 100, 187)
  dB <- rd("fig4B_data.tsv")
  for (pn in 1:2) {
    r <- rects[[pn]]; m <- panel_map(b, pn, r)
    for (t in 1:5) rect_pt(band_x[[pn]][t], band_y[[pn]][1], band_x[[pn]][t + 1] - band_x[[pn]][t], band_y[[pn]][2] - band_y[[pn]][1], fill = cols[t], alpha = alp[t])
    bars <- layer_in(b, 1, pn)
    for (i in seq_len(nrow(bars))) { cons <- bars$fill[i] == "black"
      rect_pt(m$X(bars$xmin[i]), m$Y(bars$ymax[i]), m$X(bars$xmax[i]) - m$X(bars$xmin[i]), m$Y(bars$ymin[i]) - m$Y(bars$ymax[i]),
              fill = if (cons) GREEN else (if (pn == 1) "#b3b3b3" else "#bebebe"), col = "white", lwd_pt = 0.276) }
    lab <- layer_in(b, 2, pn)
    for (xi in unique(lab$x)) { e <- lab[lab$x == xi, ]; top <- min(m$Y(bars$ymax[abs(bars$x - xi) < 1e-6])); k <- 0
      for (i in seq_len(nrow(e))) { yc <- m$Y(e$y[i]); hseg <- abs(m$Y(bars$ymax[abs(bars$x - xi) < 1e-6][i]) - m$Y(bars$ymin[abs(bars$x - xi) < 1e-6][i]))
        cons <- e$group[i] == min(lab$group)                                  # conserved = first fill group ("Jungreis")
        if (isTRUE(hseg >= 6)) text_pt(e$label[i], m$X(xi), yc + 2.1, 6.04, hjust = 0.5, col = if (cons) "white" else "black")
        else { text_pt(e$label[i], m$X(xi), top - 1.5 - k * 6.3, 6.04, hjust = 0.5, col = if (cons) GREEN else "black"); k <- k + 1 } } }
    if (pn == 1) draw_y_axis(m, tick = 2.15, tick_pt = 0.836, gap = 2.5, size = 8, base_off = 2.9, col = "#333333")
    else draw_y_axis(m, tick = 2.15, tick_pt = 0.838, gap = 1.72, size = 6.91, base_off = 2.5, col = "black")
  }
}

# ---------------- C: amino acids incorporated at stops (stacked by tier; rows N spectra / N genes, columns UAA/UAG/UGA) ----------------
# facets x from 117.78 / 249.42 / 381.06 (width 126.62), rows y 223.95-278.61 and 283.64-338.30; only the stacks are redrawn
# (axis labels, scales and the codon-distance boxes are unchanged - totals per bar do not depend on the tiers).
panel_C <- function() {
  b <- ggplot_build(P$C); lay <- b$layout$layout; XC <- c(117.78, 249.42, 381.06); YR <- list(c(223.95, 278.61), c(283.64, 338.30))
  TC <- c("#5e3c99" = "#5e3c99", "#b2abd2" = "#b2abd2", "#fdb863" = "#fdb863", "#e66101" = "#e66101", "grey" = "#bebebe")
  for (i in seq_len(nrow(lay))) mask(XC[lay$COL[i]] + 0.3, XC[lay$COL[i]] + 126.62, YR[[lay$ROW[i]]][1], YR[[lay$ROW[i]]][2] - 0.5)
  for (i in seq_len(nrow(lay))) {
    pn <- as.integer(lay$PANEL[i]); r <- c(XC[lay$COL[i]], XC[lay$COL[i]] + 126.62, YR[[lay$ROW[i]]]); m <- panel_map(b, pn, r)
    d <- layer_in(b, 1, pn); clip_to(m)
    for (j in seq_len(nrow(d))) rect_pt(m$X(d$xmin[j]), m$Y(d$ymax[j]), m$X(d$xmax[j]) - m$X(d$xmin[j]), m$Y(d$ymin[j]) - m$Y(d$ymax[j]),
                                        fill = ifelse(d$fill[j] %in% names(TC), TC[d$fill[j]], d$fill[j]), col = NA)
    popViewport()
  }
  # legend (2026-12-17, user: add tier 4; text 8 pt): replaces the stamped config/figure4_layout/legend_C.pdf (tier1-3 + nSCR,
  # Arial 9 pt, frame x 138.1-229.1, y 227.8-244.0 pt). Same style: framed row of colour patches with the label inside.
  labs <- c("tier1", "tier2", "tier3", "tier4", "nSCR"); fills <- c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "#bebebe")
  tcol <- c("white", "black", "black", "white", "black"); fs <- 8; pad <- 1.2; gap <- 0.5
  aw <- c(t = .278, i = .222, e = .556, r = .333, n = .556, S = .667, C = .722, R = .722, "1" = .556, "2" = .556, "3" = .556, "4" = .556)
  wd <- sapply(labs, function(l) sum(aw[strsplit(l, "")[[1]]]) * fs + 2 * pad)
  x0 <- 136.0; y0 <- 227.76; y1 <- 243.96; inner <- 1.8
  fw <- sum(wd) + gap * (length(wd) - 1) + 2 * inner
  mask(x0, x0 + fw, y0, y1); rect_pt(x0 + 0.48, y0 + 0.48, fw - 0.96, y1 - y0 - 0.96, col = "black", lwd_pt = 0.96)
  x <- x0 + inner
  for (k in seq_along(labs)) { rect_pt(x, 230.28, wd[k], 11.52, fill = fills[k], col = NA)
    text_pt(labs[k], x + wd[k] / 2, 238.9, fs, hjust = 0.5, col = tcol[k]); x <- x + wd[k] + gap }
}

# ---------------- D: most reliable SCR genes (conserved + Ribo-seq + MS): bars (log), aa letters, names, tier dots, stop squares ----------------
# bars every 7.715 pt from x 100.67 (7.1 pt incl. 0.928 outline), value 1 at y 442.94, 25.04 pt per decade; letters (Arial 6.69)
# at total x 2^rank (Rmd annot_star); if they would leave the plot (top 356.6) they go inside the bar, as hand-placed for Syn.
# Gene names Arial 7.65 rotated 70 deg; tier dots (6.21 pt) at y 493.3, stop squares (5.57 pt) at y 504.2, grey grid #d9d9d9.
panel_D <- function() {
  G <- rd("fig4D_genes.tsv"); dd <- rd("fig4D_data.tsv")
  TCOL <- c(tier1 = "#5e3c99", tier2 = "#b2abd2", tier3 = "#fdb863", tier4 = "#e66101"); SCOL <- c(TGA = "black", TAG = "#999999", TAA = "white")
  mask(99.65, 519, 359.0, 442.9);   # top 359 (was 356): 356-358 pt holds the bottom of panel C's codon-distance squares (fix 2026-12-07)
  mask(99.65, 519, 444.2, 487.4); mask(99.65, 519, 487.6, 509.9)
  Yd <- function(v) 442.94 - log10(v) * 25.04
  st <- min(7.715, (517.73 - 100.67) / nrow(G)); f <- st / 7.715          # >54 genes (R2: 55): squeeze to keep the x range
  for (h in c(493.13, 504.02)) line_pt(c(99.59, 517.73), c(h + 0.2, h + 0.2), 0.406, col = "#d9d9d9", lineend = "butt")
  for (i in seq_len(nrow(G))) {
    x0 <- 100.67 + (i - 1) * st; xc <- x0 + 3.55 * f; top <- Yd(G$total_count[i])
    line_pt(c(xc, xc), c(487.88, 509.67), 0.406, col = "#d9d9d9", lineend = "butt")
    rect_pt(x0 + 0.464 * f, top, 6.17 * f, 442.94 - top, fill = "white", col = "black", lwd_pt = 0.928)
    aa <- dd[dd$symbol == G$symbol[i] & !is.na(dd$Replaced_AA) & dd$Replaced_AA != "", ]
    if (nrow(aa)) { aa <- aggregate(count ~ Replaced_AA, aa, sum); aa <- aa[order(-aa$count), ]; n <- nrow(aa)
      ys <- Yd(G$total_count[i] * 2^seq_len(n)) + 2.4
      if (min(ys) - 4.8 < 356.6) ys <- top + 7.0 + (n - seq_len(n)) * 7.54          # inside the bar (as in the reference for Syn)
      for (k in seq_len(n)) text_pt(aa$Replaced_AA[k], xc, ys[k], 6.69, hjust = 0.5, fontface = 2) }
    grid.text(G$symbol[i], xc + 1.9, H - 446.2, rot = 70, just = c(1, 0.5), default.units = "native", gp = gpar(fontfamily = "Arial", fontsize = K * 7.65))
    if (!is.na(G$tier_group[i]) && G$tier_group[i] %in% names(TCOL))
      grid.circle(xc, H - 493.33, r = 2.83, default.units = "native", gp = gpar(fill = TCOL[[G$tier_group[i]]], col = "black", lwd = LW(0.555)))
    if (!is.na(G$stop_codon[i])) rect_pt(xc - 2.51, 504.22 - 2.51, 5.02, 5.02, fill = SCOL[[G$stop_codon[i]]], col = "black", lwd_pt = 0.555)
  }
}

# ---------------- E: only the Ribo-seq evidence row depends on the SCR calls (spectra, extension and conservation rows do not) ----------------
# dots r 2.027 + 0.533 outline at y 625.05; columns every 8.71 pt from 128.28 (UAA), 195.10 (UAG), 270.61 (UGA); columns ordered by
# total spectra within each stop (as in the reference); grid #d9d9d9 0.351 pt; each facet's horizontal line spans 71.41 pt.
panel_E <- function() {
  ev <- rd("fig4E_evidence.tsv")
  X0 <- c(TAA = 128.28, TAG = 195.10, TGA = 270.61); L0 <- c(TAA = 114.35, TAG = 189.87, TGA = 265.39); yc <- 625.05
  bE <- ggplot_build(P$E); lay <- bE$layout$layout                   # column order exactly as in the faithful ggplot (ties included)
  for (st in names(X0)) {
    tot <- data.frame(symbol = bE$layout$panel_params[[lay$PANEL[lay$stop_codon == st]]]$x$get_labels())
    xs <- X0[[st]] + (seq_len(nrow(tot)) - 1) * 8.71
    mask(L0[[st]], L0[[st]] + 71.41, yc - 2.9, yc + 2.9)
    line_pt(c(L0[[st]], L0[[st]] + 71.41), c(yc, yc), 0.351, col = "#d9d9d9", lineend = "butt")
    for (k in seq_along(xs)) {
      line_pt(c(xs[k], xs[k]), c(yc - 3.0, yc + 3.0), 0.351, col = "#d9d9d9", lineend = "butt")
      if (isTRUE(as.logical(ev$ribo_detected[match(tot$symbol[k], ev$symbol)])))
        grid.circle(xs[k], H - yc, r = 2.027, default.units = "native", gp = gpar(fill = "black", col = "black", lwd = LW(0.533))) }
    message(st, ": ", paste(tot$symbol, collapse = " "))
  }
}

draw_all <- function() { panel_A_left(); panel_A_right(); panel_B(); panel_C(); panel_D(); panel_E() }
legA <- tempfile(fileext = ".pdf")    # legend_A moved up LEG_A_DY pt (vector, Ghostscript page offset)
stopifnot(system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dFIXEDMEDIA", "-dDEVICEWIDTHPOINTS=595.276", "-dDEVICEHEIGHTPOINTS=841.89",
                          "-dAutoRotatePages=/None", paste0("-sOutputFile=", legA), "-c", shQuote(sprintf("<</PageOffset [0 %.2f]>> setpagedevice", LEG_A_DY)),
                          "-f", file.path(WP, "config/figure4_layout/legend_A.pdf")), env = paste0("TMPDIR=", tempdir())) == 0)
render_overlay(draw_all, REF, out, extra_stamps = c(legA, file.path(WP, "config/figure4_layout/legend_B.pdf"), file.path(WP, "config/figure4_layout/legend_D.pdf")),   # legend C drawn in panel_C (tier 4, 2026-12-17)
               overlay_only = nzchar(Sys.getenv("OVERLAY_ONLY")))
cat("wrote", out, "\n")
