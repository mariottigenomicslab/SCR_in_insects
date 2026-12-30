# Shared helpers for redrawing data panels on top of the authors' final Illustrator pages (exact layout).
# Coordinates: pt on the page, y measured from the TOP (as measured in the reference SVG). The overlay is drawn K = 10x
# larger (cairo rounds glyph metrics at 72 dpi) and shrunk back to the page size with Ghostscript (vector).
suppressPackageStartupMessages({ library(grid); library(ggplot2) })
K <- 10
LW <- function(pt) K * pt / 0.75                               # grid lwd unit = 1/96 in = 0.75 pt
page_setup <- function(width_pt, height_pt) { assign("W", width_pt, envir = globalenv()); assign("H", height_pt, envir = globalenv()) }
rect_pt <- function(x, y, w, h, fill = NA, col = NA, lwd_pt = 0, alpha = 1, ljoin = "mitre")
  grid.rect(x, H - y - h, w, h, just = c("left", "bottom"), default.units = "native",
            gp = gpar(fill = fill, col = col, lwd = LW(lwd_pt), alpha = alpha, linejoin = ljoin))
line_pt <- function(x, y, lwd_pt, col = "black", lineend = "square", lty = 1)
  grid.lines(x, H - y, default.units = "native", gp = gpar(col = col, lwd = LW(lwd_pt), lineend = lineend, lty = lty))
text_pt <- function(label, x, y_baseline, size, hjust = 0, col = "black", rot = 0, fontface = 1)
  grid.text(label, x, H - y_baseline, just = c(hjust, 0), rot = rot, default.units = "native",
            gp = gpar(fontfamily = "Arial", fontsize = K * size, col = col, fontface = fontface))
mask <- function(x0, x1, y0, y1) {   # FIG_MASK_LOG=<file>: record covered regions (used to build the clean base pages)
  if (nzchar(f <- Sys.getenv("FIG_MASK_LOG"))) cat(x0, x1, y0, y1, "\n", file = f, append = TRUE)
  rect_pt(x0, y0, x1 - x0, y1 - y0, fill = "white", col = NA) }
arial_width <- function(s, size) {
  w <- c("0"=.556,"1"=.556,"2"=.556,"3"=.556,"4"=.556,"5"=.556,"6"=.556,"7"=.556,"8"=.556,"9"=.556,
         " "=.278, "("=.333, ")"=.333, "."=.278, "%"=.889, "-"=.333, "*"=.389)
  sum(w[strsplit(as.character(s), "")[[1]]], na.rm = TRUE) * size }

# map data units of one ggplot panel onto a page rectangle r = c(x_left, x_right, y_top, y_bottom)
panel_map <- function(b, panel, r) {
  pp <- b$layout$panel_params[[panel]]; xr <- pp$x.range; yr <- pp$y.range
  list(pp = pp, r = r,
       X = function(x) r[1] + (x - xr[1]) / diff(xr) * (r[2] - r[1]),
       Y = function(y) r[4] - (pmin(pmax(y, yr[1]), yr[2]) - yr[1]) / diff(yr) * (r[4] - r[3]))
}
clip_to <- function(m) pushViewport(viewport(x = m$r[1], y = H - m$r[4], width = m$r[2] - m$r[1], height = m$r[4] - m$r[3], just = c(0, 0),
                                             default.units = "native", xscale = c(m$r[1], m$r[2]), yscale = c(H - m$r[4], H - m$r[3]), clip = "on"))
layer_in <- function(b, i, panel) { d <- b$data[[i]]; d[as.integer(d$PANEL) == panel, , drop = FALSE] }
draw_rects <- function(d, m, lwd_pt, col = "black", fill = NULL, alpha = 1)
  for (i in seq_len(nrow(d))) rect_pt(m$X(d$xmin[i]), m$Y(d$ymax[i]), m$X(d$xmax[i]) - m$X(d$xmin[i]), m$Y(d$ymin[i]) - m$Y(d$ymax[i]),
                                      fill = scales::alpha(if (is.null(fill)) d$fill[i] else fill, alpha), col = col, lwd_pt = lwd_pt)
draw_violins <- function(d, m, lwd_pt, fill_alpha = 0.6, outline = NULL) for (g in unique(d$group)) {
  e <- d[d$group == g, ]; e <- e[order(e$y), ]; hw <- e$violinwidth * (e$xmax - e$xmin) / 2
  grid.polygon(m$X(c(e$x - hw, rev(e$x + hw))), H - m$Y(c(e$y, rev(e$y))), default.units = "native",
               gp = gpar(fill = scales::alpha(e$fill[1], fill_alpha), col = if (is.null(outline)) e$colour[1] else outline, lwd = LW(lwd_pt))) }
draw_boxes <- function(d, m, lwd_pt, median_pt, fill = NA, fill_alpha = 1) for (i in seq_len(nrow(d))) with(d[i, ], {
  rect_pt(m$X(xmin), m$Y(upper), m$X(xmax) - m$X(xmin), m$Y(lower) - m$Y(upper), fill = if (identical(fill, "data")) scales::alpha(d$fill[i], fill_alpha) else fill,
          col = "black", lwd_pt = lwd_pt)
  line_pt(m$X(c(x, x)), m$Y(c(upper, ymax)), lwd_pt, lineend = "butt"); line_pt(m$X(c(x, x)), m$Y(c(lower, ymin)), lwd_pt, lineend = "butt")
  line_pt(m$X(c(xmin, xmax)), m$Y(c(middle, middle)), median_pt, lineend = "butt") })
draw_signif <- function(d, m, lwd_pt, text_size, text_gap) {
  for (i in seq_len(nrow(d))) line_pt(m$X(c(d$x[i], d$xend[i])), m$Y(c(d$y[i], d$yend[i])), lwd_pt, lineend = "round")
  for (g in unique(d$group)) { e <- d[d$group == g, ]
    text_pt(as.character(e$annotation[1]), m$X(mean(range(c(e$x, e$xend)))), m$Y(max(c(e$y, e$yend))) - text_gap, text_size, hjust = 0.5) } }
draw_lines <- function(d, m, lwd_pt, alpha = 1) for (g in unique(d$group)) { e <- d[d$group == g, ]; e <- e[order(e$x), ]
  grid.lines(m$X(e$x), H - m$Y(e$y), default.units = "native", gp = gpar(col = scales::alpha(e$colour[1], alpha), lwd = LW(lwd_pt), linejoin = "round")) }
# y ticks + labels (labels right-aligned `gap` pt left of a tick of length `tick`); skip labels within `skip` pt of the x axis
draw_y_axis <- function(m, tick, tick_pt, gap, size, base_off, col = "#333333", skip = -1, labels = NULL) {
  pp <- m$pp; br <- pp$y$breaks; lb <- if (is.null(labels)) pp$y$get_labels() else labels; ok <- !is.na(br); br <- br[ok]; lb <- lb[ok]
  for (i in seq_along(br)) { yy <- m$Y(br[i]); if (yy < m$r[3] - 0.5 || yy > m$r[4] + 0.5) next
    line_pt(c(m$r[1] - tick, m$r[1]), c(yy, yy), tick_pt, col = col, lineend = "butt")
    if (m$r[4] - yy > skip) text_pt(lb[i], m$r[1] - tick - gap, yy + base_off, size, hjust = 1) } }

# render the overlay (function draw()) at K x, shrink to the page, optionally stamp extra vector layers, stamp on the reference
render_overlay <- function(draw, ref_pdf, out, extra_stamps = character(0), overlay_only = FALSE) {
  big <- tempfile(fileext = ".pdf"); ov <- tempfile(fileext = ".pdf")
  cairo_pdf(big, width = K * W / 72, height = K * H / 72, family = "Arial", bg = "transparent")
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H))); draw(); popViewport(); invisible(dev.off())
  stopifnot(system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", sprintf("-dDEVICEWIDTHPOINTS=%.3f", W), sprintf("-dDEVICEHEIGHTPOINTS=%.3f", H),
                            "-dFIXEDMEDIA", "-dPDFFitPage", "-dAutoRotatePages=/None", paste0("-sOutputFile=", ov), big), env = paste0("TMPDIR=", tempdir())) == 0)
  for (st in extra_stamps) { o2 <- tempfile(fileext = ".pdf"); stopifnot(system2("pdftk", c(ov, "stamp", st, "output", o2)) == 0); ov <- o2 }
  if (overlay_only) file.copy(ov, out, overwrite = TRUE) else stopifnot(system2("pdftk", c(ref_pdf, "stamp", ov, "output", out)) == 0)
  invisible(out)
}
