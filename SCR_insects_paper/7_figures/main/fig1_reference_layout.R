# Figure 1 in the EXACT published layout: the user's final Illustrator page
# (docs/manuscript/figures_original/figure1_..._A4_frame_version2.pdf) is kept as the base layer (panel A, letters, frame,
# legends, decorations untouched); the data-driven artwork of each panel is redrawn from a run's data in the same
# positions, sizes, line widths and colours, in Arial (Myriad Pro of the Venn replaced by Arial, user request
# 2026-11-27), and stamped on top (pdftk). Geometry measured from the reference (inkscape --query-all + SVG text runs;
# config/figure1_layout/). All coordinates are in pt on the A4 page, y measured from the top.
#
# Usage: Rscript --vanilla workflow/figures/fig1_reference_layout.R <fig1 data dir> <out.pdf> <fig1F dir>
#   <fig1 data dir> = output of fig1_BCDE.R (fig1B_data.tsv, fig1_numbers.tsv, ...)
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(grid); library(jsonlite); library(ggplot2); library(ggsignif); library(ggnewscale) })
args <- commandArgs(TRUE); stopifnot(length(args) >= 2)
dd <- args[1]; out <- args[2]; fdir <- if (length(args) >= 3) args[3] else file.path(dirname(dd), "fig1F")
# Revision fixes (FIG_REVISION_FIXES=1; user approval 2026-12-04, paper/qc/figure_audit_r1.md). Default off, so the
# faithful/published-layout outputs stay byte-identical; with the switch on, outputs must get NEW file names.
REV <- Sys.getenv("FIG_REVISION_FIXES") == "1"
REF <- "7_figures/static/bases/Figure1_base.pdf"   # clean static base (no data content); see 7_figures/static/README.md
W <- 595.276; H <- 841.89
geo <- fromJSON(file.path(WP, "config/figure1_layout/BC_reference_geometry.json"))
num <- read.delim(file.path(dd, "fig1_numbers.tsv"), stringsAsFactors = FALSE)
nval <- function(panel, item) num$value[num$panel == panel & num$item == item]
# The page is drawn K = 10 times larger and shrunk to A4 afterwards (Ghostscript, vector): at the PDF device's
# 72 dpi, cairo rounds glyph advances/metrics to whole units (Arial digit 3.336 pt -> 3 pt; baseline off by ~0.55 pt);
# at 10x the rounding is negligible. Native coordinates stay in pt; only line widths and font sizes are scaled.
K <- 10
LW <- function(pt) K * pt / 0.75                               # grid lwd unit = 1/96 in = 0.75 pt
# helpers take y measured from the TOP of the page (as in the reference measurements) and convert to grid's
# bottom-up native units (yscale 0..H); a flipped yscale would make rectangles grow upwards.
rect_pt <- function(x, y, w, h, fill = NA, col = NA, lwd_pt = 0, alpha = 1, ljoin = "mitre")
  grid.rect(x, H - y - h, w, h, just = c("left", "bottom"), default.units = "native",
            gp = gpar(fill = fill, col = col, lwd = LW(lwd_pt), alpha = alpha, linejoin = ljoin))
line_pt <- function(x, y, lwd_pt, col = "black", lineend = "square")
  grid.lines(x, H - y, default.units = "native", gp = gpar(col = col, lwd = LW(lwd_pt), lineend = lineend))
text_pt <- function(label, x, y_baseline, size, hjust = 0)
  grid.text(label, x, H - y_baseline, just = c(hjust, 0), default.units = "native",          # vjust 0 = baseline
            gp = gpar(fontfamily = "Arial", fontsize = K * size, col = "black"))
mask <- function(x0, x1, y0, y1) {   # FIG_MASK_LOG=<file>: record covered regions (used to build the clean base pages)
  if (nzchar(f <- Sys.getenv("FIG_MASK_LOG"))) cat(x0, x1, y0, y1, "\n", file = f, append = TRUE)
  rect_pt(x0, y0, x1 - x0, y1 - y0, fill = "white", col = NA) }
# exact Arial advance widths (em) for the characters used in labels
arial_width <- function(s, size) { w <- c("0"=.556,"1"=.556,"2"=.556,"3"=.556,"4"=.556,"5"=.556,"6"=.556,"7"=.556,"8"=.556,"9"=.556,
  " "=.278, "("=.333, ")"=.333, "."=.278, "%"=.889, "-"=.333, "*"=.389, "|"=.26); v <- w[strsplit(as.character(s), "")[[1]]]; v[is.na(v)] <- .5; sum(v) * size }   # other characters ~0.5 em

# ---------------- panel B: score histogram ----------------
# Reference geometry (15-point score): plot area x 354.3-441.1 (axis), bands to x 450.4, y 88.8 (top) - 160.0 (score 0);
# one score unit = (160.0 - 88.8) / (SCORE_MAX + 1); within a score row the conserved bar is on top, each bar half a
# unit high; x axis: ggplot range expanded by 5 % each side (axis length 87.0 pt for 1.1047 x max count, measured).
# For a different score scale (R2: 0-9) the y ticks/labels, band edges and the connector fans from panel A follow;
# the four stop icons on the fans are re-stamped unchanged (config/figure1_layout/tier_stop_icons.pdf).
panel_B <- function() {
  b <- read.delim(file.path(dd, "fig1B_data.tsv"))
  # optional held-out ultrastop controls (fig1_BCDE.R with FIG1B_ULTRASTOP=1): third bar per score row, dark red
  uf <- file.path(dd, "fig1B_ultrastop_data.tsv"); US <- file.exists(uf); us <- if (US) read.delim(uf) else NULL
  if (US) b <- rbind(b, data.frame(final_score = us$final_score, Jungreis_predicted = NA, n = us$n))   # for widths/collisions
  smax <- as.numeric(nval("B", "score_max")); tmin <- sapply(c("tier1", "tier2", "tier3"), function(t) as.numeric(nval("B", paste0("min_score_", t))))
  ytop <- 88.8; yzero <- 160.0; u <- (yzero - ytop) / (smax + 1); yof <- function(score) yzero - score * u
  maxn <- max(b$n); per_gene <- 87.0 / (1.1047 * maxn); x0 <- 354.1 + 0.05 * maxn * per_gene * 1.1047 / 1.1
  # masks: plot area + bands, fans, y ticks/labels, x ticks/labels
  mask(320.12, 354.25, 88.55, 160.45); mask(352.5, 354.25, 86.0, 160.45); mask(354.33, 451.2, 88.55, 159.62); mask(352.0, 446.0, 160.25, 167.9)
  for (sc in seq(3, 15, by = 3)) { bl <- 160.0 - sc * 4.445 + 1.946; mask(344.2, 351.7, bl - 5.35, bl + 0.35) }   # old tick labels only (keeps the axis title)
  edges <- c(ytop, yof(tmin[["tier1"]] - 0.5), yof(tmin[["tier2"]] - 0.5), yof(tmin[["tier3"]] - 0.5), yzero - 0.04)
  if (REV) {                                       # audit 6: shrink the gene axis until every tier label has a free row
    right_ <- 447.7773 + 0.333 * 6; per0 <- per_gene
    fits <- function(pg) { xo <- 354.1 + 0.05 * maxn * pg * 1.1047 / 1.1
      all(sapply(1:4, function(i) { wdt <- arial_width(nval("B", paste0("tier", i, " label")), 6)
        rows <- (1:smax)[yof(1:smax) > edges[i] & yof(1:smax) < edges[i + 1]]
        cand <- seq(edges[i] + 5.2, edges[i + 1] - 0.6, by = 0.25)
        any(!sapply(cand, function(bl) any(sapply(rows, function(sc) { yr <- c(yof(sc) - u / 2, yof(sc) + u / 2)
          (xo + max(b$n[b$final_score == sc], 0) * pg) > right_ - wdt && yr[2] > bl - 4.6 && yr[1] < bl + 0.4 })))) })) }
    while (!fits(per_gene) && per_gene > 0.5 * per0) per_gene <- per_gene * 0.97
    x0 <- 354.1 + 0.05 * maxn * per_gene * 1.1047 / 1.1
  }
  cols <- c("#5e3c99", "#b2abd2", "#fdb863", "#e66101")
  left <- rbind(c(124.65, 133.74), c(133.73, 142.63), c(142.64, 151.54), c(151.61, 160.30))   # fan edges at the tier boxes (x 320.1)
  for (i in 1:4) {
    rect_pt(354.3, edges[i], 96.1, edges[i + 1] - edges[i], fill = cols[i], alpha = 0.6)
    grid.polygon(c(320.12, 320.12, 354.3, 354.3), H - c(left[i, 1], left[i, 2], edges[i + 1], edges[i]), default.units = "native",
                 gp = gpar(fill = cols[i], col = NA, alpha = 0.6))
  }
  nb <- if (US) 3 else 2                           # bars per score row: conserved, other (, ultrastop)
  for (sc in 1:smax) {
    for (j in seq_len(nb)) {
      n <- if (j == 3) us$n[us$final_score == sc] else b$n[b$final_score == sc & b$Jungreis_predicted %in% (j == 1)]
      n <- if (length(n)) n else 0
      y <- yof(sc) - u / 2 + (j - 1) * u / nb
      rect_pt(x0, y, n * per_gene, u / nb, fill = c("#1d700f", "white", "#AB0202")[j], col = "black", lwd_pt = if (nb == 3) 0.4 else 0.595)
    }
  }
  line_pt(c(354.3, 354.3), c(88.6, 160.0), 0.393); line_pt(c(354.3, 441.1), c(160.0, 160.0), 0.393)
  grid.text("SCR score", 343.5176, H - 139.224, rot = 90, just = c(0, 0), default.units = "native",   # axis title (under the fan mask)
            gp = gpar(fontfamily = "Arial", fontsize = K * 7, col = "black"))
  for (sc in 1:smax) line_pt(c(352.8, 354.3), rep(yof(sc), 2), 0.595, lineend = "butt")
  for (sc in seq(3, smax, by = 3)) text_pt(sc, 351.36, yof(sc) + 1.946, 7, hjust = 1)
  axmax <- (441.1 - x0) / per_gene                 # genes that fit on the drawn axis (= maxn x ~1.05 unless REV rescaled)
  brk <- pretty(c(0, maxn), n = 4); if (length(brk) > 5) brk <- pretty(c(0, maxn), n = 3); brk <- brk[brk <= if (REV) axmax else maxn * 1.05]   # <= 5 labels as in the reference
  for (v in brk) { xv <- x0 + v * per_gene; line_pt(c(xv, xv), c(160.2, 161.7), 0.595, lineend = "butt"); text_pt(v, xv + 0.16, 166.68, 6, hjust = 0.5) }
  # tier labels: same position relative to their band as in the reference (tiers 1-2 near the top, 3-4 near the
  # bottom); moved to the band row with the shortest bars if a bar would run under the label
  right <- 447.7773 + 0.333 * 6; ref_rel <- c(94.338 - 88.8, 114.066 - 108.8, 144.4 - 142.428, 160.0 - 157.008)
  for (i in 1:4) {
    lbl <- nval("B", paste0("tier", i, " label")); wdt <- arial_width(lbl, 6)
    base <- if (i <= 2) edges[i] + ref_rel[i] else edges[i + 1] - ref_rel[i]
    rows <- (1:smax)[yof(1:smax) > edges[i] & yof(1:smax) < edges[i + 1]]
    blocked <- function(bl) any(sapply(rows, function(sc) { n <- sum(b$n[b$final_score == sc]); yr <- c(yof(sc) - u / 2, yof(sc) + u / 2)
      (x0 + max(b$n[b$final_score == sc], 0) * per_gene) > right - wdt && yr[2] > bl - 4.6 && yr[1] < bl + 0.4 }))
    if (blocked(base)) { cand <- seq(edges[i] + 5.2, edges[i + 1] - 0.6, by = 0.25); ok <- cand[!sapply(cand, blocked)]
      if (length(ok)) base <- ok[which.min(abs(ok - base))] }
    if (blocked(base)) rect_pt(right - wdt - 0.8, base - 5.0, wdt + 1.2, 6.0, fill = "white", alpha = 0.85)   # no free row: label box
    text_pt(lbl, right, base, 6, hjust = 1)
  }
  if (US) {                                        # legend redrawn as one row of three keys (user 2026-12-16), Arial 6 (minimum
    mask(357.5, 447.5, 79.3, 88.3)                 # allowed); the base layer's 2-key legend (x 360-445, baseline 86.4) is masked
    em <- c("Conserved SCR" = 7.224, "Other" = 2.501, "Ultrastop" = 4.001)   # Arial advance widths (em)
    fs <- 6; bx <- 4.2; gb <- 0.9; gi <- 2.8; bl <- 86.4
    x <- 348.2; fills <- c("#1d700f", "white", "#AB0202")
    for (k in seq_along(em)) { rect_pt(x, bl - bx, bx, bx, fill = fills[k], col = "black", lwd_pt = 0.5)
      text_pt(names(em)[k], x + bx + gb, bl, fs, hjust = 0); x <- x + bx + gb + em[[k]] * fs + gi }
    stopifnot(x - gi < 453)                        # must end before the panel letter C (x 455.4)
  }
}


# ---------------- panel D ----------------
# D1 stacked bars (model support per tier): bars only (the coloured tier columns and frames are the user's Illustrator
# elements and stay); 100 % = 79.87 pt above the axis at y 279.62; columns every 21.71 pt from x 105.81.
# D2-D4 violins: ggplot_build() of the saved sub-plots gives violin outlines, box statistics, significance brackets and
# axis ranges; they are mapped onto the plot areas measured in the reference, with the reference styling.
cond_text <- function(label, x, y_baseline, size, hjust = 0, col = "black")    # Illustrator text is condensed to 94.8 %
  grid.text(label, x, H - y_baseline, just = c(hjust, 0), default.units = "native",  # (drawn uncondensed: <= 5 % wider)
            gp = gpar(fontfamily = "Arial", fontsize = K * size, col = col))
panel_D <- function() {
  parts <- readRDS(file.path(dd, "fig1_panels.rds"))$D_parts
  # D1
  st <- read.delim(file.path(dd, "fig1D_model_support_data.tsv"))
  tiers <- c("tier1", "tier2", "tier3", "tier4"); fills <- c(`1` = "#dddddd", `2` = "#999999", `3` = "#555555")
  for (i in 1:4) {
    xc <- 105.81 + (i - 1) * 21.71; mask(xc - 8.3, xc + 8.3, 199.4, 279.3)
    y <- 279.62
    for (m in c("3", "2", "1")) {
      d <- st[st$final_score_group == tiers[i] & st$how_many_models_predicted == m, ]; h <- d$prop / 100 * 79.87
      rect_pt(xc - 8.145, y - h, 16.29, h, fill = fills[[m]], col = "white", lwd_pt = 0.171)
      if (d$prop > 10) cond_text(d$n, xc, y - h / 2 + 1.76, 7, hjust = 0.5, col = if (m == "1") "black" else "white")   # as in the reference
      y <- y - h
    }
  }
  # D2-D4
  rects <- list(c(209.6, 295.57, 196.23, 280.455), c(326.06, 412.03, 196.23, 280.455), c(437.98, 516.95, 195.83, 280.04))
  for (j in 1:3) violin_panel(parts[[j + 1]], rects[[j]], sci = (j == 3))
}
violin_panel <- function(p, r, sci = FALSE) {
  b <- ggplot2::ggplot_build(p); pp <- b$layout$panel_params[[1]]
  xr <- pp$x.range; yr <- pp$y.range
  X <- function(x) r[1] + (x - xr[1]) / diff(xr) * (r[2] - r[1]); Y <- function(y) r[4] - (y - yr[1]) / diff(yr) * (r[4] - r[3])
  # plot area; top kept below the strip box's bottom edge (base line 195.7-196.4 pt; layout fix 2026-12-09: it was masked)
  mask(r[1] + 0.4, r[2] + 0.5, max(r[3] - 0.2, 196.45), r[4] - 0.4)
  brks <- pp$y$breaks; brks <- brks[!is.na(brks)]
  old_lab_left <- r[1] - 1.91 - 1.53 - if (sci) 15.0 else 12.5                    # "3*10-3" labels are wider
  mask(old_lab_left, r[1] - 0.4, r[3] - 6, r[4] + 3.2)                            # old y ticks and labels
  pushViewport(viewport(x = r[1], y = H - r[4], width = r[2] - r[1], height = r[4] - r[3], just = c(0, 0),
                        default.units = "native", xscale = c(r[1], r[2]), yscale = c(H - r[4], H - r[3]), clip = "on"))
  v <- b$data[[1]]
  for (g in unique(v$group)) {
    d <- v[v$group == g, ]; d <- d[order(d$y), ]; hw <- d$violinwidth * (d$xmax - d$xmin) / 2
    grid.polygon(X(c(d$x - hw, rev(d$x + hw))), H - Y(c(d$y, rev(d$y))), default.units = "native",
                 gp = gpar(fill = scales::alpha(d$fill[1], 0.6), col = d$colour[1], lwd = LW(0.301)))
  }
  bx <- b$data[[2]]
  for (i in seq_len(nrow(bx))) with(bx[i, ], {
    rect_pt(X(xmin), Y(upper), X(xmax) - X(xmin), Y(lower) - Y(upper), fill = NA, col = "black", lwd_pt = 0.483)
    line_pt(X(c(x, x)), Y(c(upper, ymax)), 0.483, lineend = "butt"); line_pt(X(c(x, x)), Y(c(lower, ymin)), 0.483, lineend = "butt")
    line_pt(X(c(xmin, xmax)), Y(c(middle, middle)), 0.962, lineend = "butt")
  })
  sg <- b$data[[3]]
  for (i in seq_len(nrow(sg))) line_pt(X(c(sg$x[i], sg$xend[i])), Y(c(sg$y[i], sg$yend[i])), 0.301, lineend = "round")
  for (g in unique(sg$group)) {
    d <- sg[sg$group == g, ]; top <- d[which.max(d$y + d$yend), ]
    xm <- mean(range(c(d$x, d$xend))); ym <- max(c(d$y, d$yend))
    text_pt(as.character(d$annotation[1]), X(xm), Y(ym) - 0.68 + if (REV) 2.2 else 0, if (REV) 6 else 3.1885, hjust = 0.5)   # REV: audit 1
  }
  popViewport()
  # y ticks and labels
  for (v_ in brks) {
    yy <- Y(v_); if (yy < r[3] - 0.5 || yy > r[4] + 0.5) next
    line_pt(c(r[1] - 1.91, r[1]), c(yy, yy), 0.768, col = "#333333", lineend = "butt")
    xr_ <- r[1] - 1.91 - 1.53
    if (!sci) text_pt(formatC(v_, format = "f", digits = 1), xr_, yy + 2.3, 6.377, hjust = 1)
    else {
      m <- round(v_ / 1e-3)
      if (m == 0) text_pt("0", xr_, yy + 2.3, 6.377, hjust = 1) else {
        text_pt("-3", xr_, yy + 2.3 - 3.13, 4.33, hjust = 1)
        w_sup <- arial_width("-", 4.33) + arial_width("3", 4.33)
        text_pt(if (m == 1) "10" else paste0(m, if (REV) "\u00d710" else "*10"), xr_ - w_sup - 0.1, yy + 2.3, 6.3, hjust = 1)
      }
    }
  }
}


# ---------------- panel E: paired violins (canonical CDS vs SCR extension) ----------------
# Plot areas: y axes at x 97.05 / 205.00 / 315.44 / 425.88, width 92.74, y 315.17 (top) - 372.94 (axis).
# Styles measured: stripes #bebebe/#404040 at 40 % opacity with 0.219 outline; violins outline 0.219; boxes 0.173
# (median 0.349) with fill at 60 % opacity; outliers 60 % opacity; ticks #333333 0.555; labels Arial 6, 1.2 pt gap.
panel_E <- function() {
  parts <- readRDS(file.path(dd, "fig1_panels.rds"))$E_parts
  for (j in 1:4) {
    x0 <- c(97.05, 205.00, 315.44, 425.88)[j]; r <- c(x0, x0 + 92.74, 315.17, 372.94)
    b <- ggplot2::ggplot_build(parts[[j]]); pp <- b$layout$panel_params[[1]]; xr <- pp$x.range; yr <- pp$y.range
    X <- function(x) r[1] + (x - xr[1]) / diff(xr) * (r[2] - r[1]); Y <- function(y) r[4] - (pmin(pmax(y, yr[1]), yr[2]) - yr[1]) / diff(yr) * (r[4] - r[3])
    mask(r[1] + 0.3, r[2] + 0.3, r[3] - 0.3, r[4] - 0.3); mask(r[1] - 16.5, r[1] - 0.3, r[3] - 4, r[4] + 3)
    pushViewport(viewport(x = r[1], y = H - r[4], width = r[2] - r[1], height = r[4] - r[3], just = c(0, 0), default.units = "native",
                          xscale = c(r[1], r[2]), yscale = c(H - r[4], H - r[3]), clip = "on"))
    bg <- b$data[[1]]
    for (i in seq_len(nrow(bg))) rect_pt(X(bg$xmin[i]), Y(bg$ymax[i]), X(bg$xmax[i]) - X(bg$xmin[i]), Y(bg$ymin[i]) - Y(bg$ymax[i]),
                                         fill = scales::alpha(bg$fill[i], 0.4), col = "black", lwd_pt = 0.219)
    v <- b$data[[2]]
    for (g in unique(v$group)) {
      d <- v[v$group == g, ]; d <- d[order(d$y), ]; hw <- d$violinwidth * (d$xmax - d$xmin) / 2
      grid.polygon(X(c(d$x - hw, rev(d$x + hw))), H - Y(c(d$y, rev(d$y))), default.units = "native",
                   gp = gpar(fill = d$fill[1], col = "black", lwd = LW(0.219)))
    }
    bx <- b$data[[3]]
    for (i in seq_len(nrow(bx))) with(bx[i, ], {
      rect_pt(X(xmin), Y(upper), X(xmax) - X(xmin), Y(lower) - Y(upper), fill = scales::alpha(fill, 0.6), col = "black", lwd_pt = 0.173)
      line_pt(X(c(x, x)), Y(c(upper, ymax)), 0.173, lineend = "butt"); line_pt(X(c(x, x)), Y(c(lower, ymin)), 0.173, lineend = "butt")
      line_pt(X(c(xmin, xmax)), Y(c(middle, middle)), 0.349, lineend = "butt")
      out <- unlist(outliers)
      if (length(out)) grid.points(rep(X(x), length(out)), H - Y(out), pch = 16, size = unit(0.45, "bigpts") * K, default.units = "native",
                                   gp = gpar(col = scales::alpha("black", 0.6)))
    })
    popViewport()
    brks <- pp$y$breaks; labs <- pp$y$get_labels(); ok <- !is.na(brks); brks <- brks[ok]; labs <- labs[ok]
    for (i in seq_along(brks)) { yy <- Y(brks[i])
      line_pt(c(r[1] - 1.4, r[1]), c(yy, yy), 0.555, col = "#333333", lineend = "butt")
      if (r[4] - yy > 2) text_pt(labs[i], r[1] - 1.4 - 1.2, yy + 2.15, 6, hjust = 1) }   # label on the x axis omitted (as in the reference)
  }
}


# ---------------- panel F: metagene windows ----------------
# Plot areas: y axes at x 97.68 / 186.63 / 278.41 / 367.37 / 456.32; widths 67.51, 67.51, 64.68, 64.68, 64.68;
# y 418.66 (top) - 499.04 (axis). Lines 0.93 pt at 80 % opacity; ticks #333333 0.389, 1 pt; y labels Arial 5.926, gap 1.14.
# The legend (user's Illustrator box, x 471.4-520.7, y 423.9-466.0) lies inside the last window and is kept.
panel_F <- function() {
  wins <- readRDS(file.path(fdir, "fig1F_window_panels.rds"))
  x0s <- c(97.68, 186.63, 278.41, 367.37, 456.32); ws <- c(67.51, 67.51, 64.68, 64.68, 64.68)
  for (j in 1:5) {
    r <- c(x0s[j], x0s[j] + ws[j], 418.66, 499.04)
    b <- ggplot2::ggplot_build(wins[[j]]); pp <- b$layout$panel_params[[1]]; xr <- pp$x.range; yr <- pp$y.range
    X <- function(x) r[1] + (x - xr[1]) / diff(xr) * (r[2] - r[1]); Y <- function(y) r[4] - (y - yr[1]) / diff(yr) * (r[4] - r[3])
    top <- r[3] + 0.6                                                          # keeps the bottom edge of the strip boxes
    if (j < 5) mask(r[1] + 0.2, r[2] + 0.2, top, r[4] - 0.2) else {
      mask(r[1] + 0.2, 471.2, top, r[4] - 0.2); mask(471.2, r[2] + 0.2, 466.3, r[4] - 0.2); mask(471.2, r[2] + 0.2, top, 423.5) }
    mask(r[1] - if (j == 1) 13.9 else 15.5, r[1] - 0.2, top, r[4] + 3)          # window 1: keeps the y-axis title
    pushViewport(viewport(x = r[1], y = H - r[4], width = r[2] - r[1], height = r[4] - r[3], just = c(0, 0), default.units = "native",
                          xscale = c(r[1], r[2]), yscale = c(H - r[4], H - r[3]), clip = "on"))
    d <- b$data[[1]]
    for (g in unique(d$group)) { e <- d[d$group == g, ]; e <- e[order(e$x), ]
      grid.lines(X(e$x), H - Y(e$y), default.units = "native", gp = gpar(col = scales::alpha(e$colour[1], 0.8), lwd = LW(0.93), linejoin = "round")) }
    popViewport()
    brks <- pp$y$breaks; labs <- pp$y$get_labels(); ok <- !is.na(brks); brks <- brks[ok]; labs <- labs[ok]
    for (i in seq_along(brks)) { yy <- Y(brks[i]); if (yy < r[3] - 0.5) next
      line_pt(c(r[1] - 1.0, r[1]), c(yy, yy), 0.389, col = "#333333", lineend = "butt")
      text_pt(labs[i], r[1] - 1.0 - 1.14, yy + 2.05, 5.926, hjust = 1) }
  }
}

# ---------------- panel C: Venn diagram (circles unchanged, numbers recomputed) ----------------
panel_C <- function() {
  mask(465.0, 524.5, 94.6, 161.5)                               # stops before the orange A4 frame
  for (i in seq_len(nrow(geo$circles))) {
    ci <- geo$circles[i, ]
    grid.circle(ci$cx, H - ci$cy, ci$r_outer - 0.105, default.units = "native", gp = gpar(fill = NA, col = "#231f20", lwd = LW(0.21)))
  }
  adv <- 3.4538                                                   # Myriad digit advance in the reference (6.7307 pt)
  ctr <- function(xl, nd) xl + nd * adv / 2
  pos <- list(GBM_only = c(ctr(470.68, 3), 118.253), LR_only = c(ctr(503.56, 3), 118.253), NNET_only = c(ctr(487.52, 3), 143.897),
              GBM_LR = c(ctr(487.52, 3), 116.476), LR_NNET = c(ctr(498.27, 3), 134.205), GBM_NNET = c(ctr(477.04, 3), 134.205),
              all_three = c(ctr(487.52, 3), 125.704))
  for (k in names(pos)) text_pt(nval("C", k), pos[[k]][1], pos[[k]][2], 6.7307, hjust = 0.5)
  text_pt("GBM", 477.6, 100.171, 6.7307, 0.5); text_pt("LR", 503.3, 100.218, 6.7307, 0.5); text_pt("NNET", 493.2, 159.967, 6.7307, 0.5)
}

overlay <- tempfile(fileext = ".pdf")
big <- tempfile(fileext = ".pdf")
cairo_pdf(big, width = K * W / 72, height = K * H / 72, family = "Arial", bg = "transparent")
pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
panel_B(); panel_C(); panel_D(); panel_E(); panel_F()
popViewport(); invisible(dev.off())
stopifnot(system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dDEVICEWIDTHPOINTS=595.276", "-dDEVICEHEIGHTPOINTS=841.89",
                          "-dFIXEDMEDIA", "-dPDFFitPage", paste0("-sOutputFile=", overlay), big), env = paste0("TMPDIR=", tempdir())) == 0)
icons <- file.path(WP, "config/figure1_layout/tier_stop_icons.pdf")                # stop icons go back on top of the redrawn fans
ov2 <- tempfile(fileext = ".pdf"); stopifnot(system2("pdftk", c(overlay, "stamp", icons, "output", ov2)) == 0)
if (nzchar(Sys.getenv("OVERLAY_ONLY"))) file.copy(ov2, out, overwrite = TRUE) else
  stopifnot(system2("pdftk", c(REF, "stamp", ov2, "output", out)) == 0)
cat("wrote", out, "\n")
