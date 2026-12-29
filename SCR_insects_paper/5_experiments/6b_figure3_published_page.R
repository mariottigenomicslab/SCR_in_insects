#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/fig3_screen_luciferase/31_fig3_reference_layout.R (working project). Change: the helper file
#   and the published page are arguments (behaviour-preserving refactor); drawing code unchanged.
# Fig. 3 in the EXACT published layout (user decision 2026-12-04): the user's final Illustrator page
# docs/manuscript/figures_original/figure4_v6_in_a4_frame.pdf (= paper Figure 3, panels A-K) is the base, unchanged.
# Category: bioRxiv v1 original figure; behaviour-preserving layout change (values unchanged).
# Why only panel I changes: the screen (D-G) and luciferase (H-K) data are fixed (library + measurements; rebuilt from
#   T7/T9/T12 by 00-30 in this folder and verified identical in value). The only version-dependent element is the tier digit
#   under each gene in panel I, read from panel_I_tier_marks.tsv (written by 30_fig3_panels.R for the version).
#   - tier_shown == published digit             -> original digit kept;
#   - tier_shown with dagger (no tier in version) -> original digit kept + superscript dagger; no footnote on the page (user, 2026-12-07): explain † in the legend;
#   - different digit                            -> original digit masked and redrawn (Arial 8 pt, as in the reference).
# Positions measured in the reference (pdftotext -bbox + inkscape SVG): digits Arial 8 pt, baseline 669.81 pt from top.
# Usage: Rscript --vanilla 6b_figure3_published_page.R <panel_I_tier_marks.tsv> <out.pdf> <label> <helpers.R> <published page PDF> [--no-panel-K] [--min-text-6pt]
# Needs ghostscript (gs) and pdftk.
# THE PAPER (final page supplied by the authors, 2026-12-28) uses only --no-dagger: panel K is no longer on the page, and the page
#   and its legend have no dagger. The script still checks every tier digit against the catalogue; genes without a tier in
#   the final catalogue (Lcp65Ag2, Reb) are listed in Figure3_marks_used.tsv (column dagger).
# The two options below belong to the previous page and must not be used with the final one.
# Option --no-panel-K (user request 2026-12-17; layout change, values unchanged): panel K (Rluc stop/sense ratio boxplot,
#   HEK293/S2, n = 8) moves to another figure. Its area (label "K", strips, legend, axes, data) is covered with white and
#   left EMPTY; no other panel moves or changes. Measured on the reference: K spans x 311.2-451.5 pt, y 691.5-851 pt
#   (from top); the shaded panel-I block ends at x 309.5 pt, the orange frame starts at x 453.75 pt, the panel-J axis title
#   ends at y 691 pt. Note: this is a white mask stamped on the vector page, so panel K's objects remain underneath in the
#   PDF (invisible, but its text is still extractable, e.g. by pdftotext); no PDF redaction tool is installed.
# Option --min-text-6pt (user font rule 2026-12-17: significance stars may stay small, all other text >= 6 pt at print size,
#   page printed 1:1; layout change, values unchanged). Sizes read with Ghostscript txtwrite on the reference:
#   - "NR" labels in panel I (Arial Bold 3.94-4.39 pt; S2 CG31140 x2, HEK293 Lcp65Ag2, C2C12 Lcp65Ag2 x2 drawn on top of
#     each other in the reference, C2C12 Adgf-A) -> 6.0 pt (the two S2 labels sit 9 pt apart, so 6 pt is the most that fits);
#   - "&" of "(&)" in panel B (5.33 pt) -> 6.0 pt (same size as the "#" of "(#)" above it);
#   - tier-mark daggers drawn by this script (5 pt) -> 6.0 pt.
#   The reference itself is never modified: a temporary copy is uncompressed (pdftk), the text matrices (Tm) of exactly these
#   text objects are rewritten in place (same byte length, each must match once; glyphs stay centred on their old centre,
#   C2C12 Adgf-A NR baseline 1.3 pt lower to clear the bracket above, the two S2 CG31140 NR 0.4 pt further apart); each NR
#   is drawn in nested form XObjects whose /BBox hugged the old glyphs, so those /BBox entries are widened to the page (same byte length,
#   space-padded). The copy is then recompressed and used as the base.
#   Remaining text < 6 pt after this option: significance stars (3.1-3.4 pt, allowed) and the panel-G gene labels (5.78 pt):
#   these sit inside drawn label boxes that would have to be redrawn, so they are left unchanged.
OPTS <- c("--no-panel-K", "--min-text-6pt", "--no-dagger")
args <- commandArgs(TRUE)
if (length(args) < 5 || !all(args[-(1:5)] %in% OPTS)) stop("usage: Rscript 6b_figure3_published_page.R <panel_I_tier_marks.tsv> <out.pdf> <label> <reference_layout_helpers.R> <published page PDF> [--no-panel-K] [--min-text-6pt]")
source(args[4])
NO_K <- "--no-panel-K" %in% args[-(1:5)]
MIN6 <- "--min-text-6pt" %in% args[-(1:5)]
DAGGER <- !("--no-dagger" %in% args[-(1:5)])
M <- read.delim(args[1], stringsAsFactors = FALSE, check.names = FALSE); out <- args[2]; VERSION <- args[3]
if (file.exists(out)) stop("output exists, choose a new name: ", out)
REF <- args[5]
page_setup(602.985, 930.435)

if (MIN6) {   # patched copy of the reference with enlarged NR / "&" (see header)
  # old size, old x/y (form coordinates, written exactly as in the reference), new size, glyph advance (em),
  # extra baseline shift (pt; negative = down on the page)
  P <- data.frame(s0 = c("3.9356", "3.9356", "3.9356", "4.3738", "4.3738", "4.3905", "5.3336"),
                  e0 = c("35.9189", "255.3755", "255.0034", "279.7612", "288.7261", "254.9624", "244.9922"),
                  f0 = c("168.5244", "195.1426", "192.458", "336.1826", "337.6035", "221.5566", "637.8242"),
                  s1 = 6, adv = c(rep(1.444, 6), 0.667), df = c(-1.3, rep(0, 6)),
                  dx = c(0, 0, 0, -0.4, 0.4, 0, 0), stringsAsFactors = FALSE)   # S2 CG31140 pair spread 0.8 pt apart
  fmt <- function(v, like) formatC(v, format = "f", digits = nchar(sub("^[^.]*\\.", "", like)))   # same decimals as the original
  tm <- function(s, e, f) paste(s, "0 0", s, e, f, "Tm")
  unc <- tempfile(fileext = ".pdf"); pat <- tempfile(fileext = ".pdf"); ref2 <- tempfile(fileext = ".pdf")
  stopifnot(system2("pdftk", c(REF, "output", unc, "uncompress")) == 0)
  raw <- readBin(unc, "raw", file.size(unc))
  txt <- rawToChar(replace(raw, raw == as.raw(0), as.raw(1))); Encoding(txt) <- "bytes"   # byte string (NUL swapped) for searching
  for (i in seq_len(nrow(P))) with(P[i, ], {
    old <- tm(s0, e0, f0)
    new <- tm(fmt(s1, s0), fmt(as.numeric(e0) - (s1 - as.numeric(s0)) * adv / 2 + dx, e0), fmt(as.numeric(f0) + df, f0))
    stopifnot(nchar(old) == nchar(new))                              # same byte length: stream /Length stays valid
    at <- gregexpr(old, txt, fixed = TRUE, useBytes = TRUE)[[1]]
    if (length(at) != 1 || at[1] < 0) stop("text matrix not found exactly once: ", old)
    raw[at:(at + nchar(old) - 1)] <<- charToRaw(new)
    if (adv > 1) {   # each NR sits in nested form XObjects whose /BBox hugs the old glyphs (clips larger text): every
                     # /BBox with exactly that rectangle (the NR form and its wrapper groups) is widened to the page
      bb <- gregexpr("/BBox \\[[^]]*\\]", substr(txt, max(1, at - 600), at), useBytes = TRUE)[[1]]
      stopifnot(bb[1] > 0); k <- length(bb)
      box <- substr(txt, max(1, at - 600) + bb[k] - 1, max(1, at - 600) + bb[k] - 2 + attr(bb, "match.length")[k])
      rep_ <- formatC("/BBox [0 0 603 931]", width = -nchar(box)); stopifnot(nchar(rep_) == nchar(box))  # space-padded
      for (b0 in gregexpr(box, txt, fixed = TRUE, useBytes = TRUE)[[1]]) raw[b0:(b0 + nchar(box) - 1)] <<- charToRaw(rep_)
    }
  })
  writeBin(raw, pat)
  stopifnot(system2("pdftk", c(pat, "output", ref2, "compress")) == 0)
  REF <- ref2
}

# genes left to right in panel I with the left edge (pt) of the published tier digit
pos <- data.frame(symbol_key = c("ADGF-A", "BI", "YEM", "DARK", "CG6282", "NACHRALPHA1", "UNC80", "LCP65AG2", "REB", "CG31140"),
                  x = c(58.59, 88.21, 120.17, 160.98, 196.45, 221.93, 245.59, 261.28, 273.75, 292.41))
stopifnot(setequal(pos$symbol_key, M$symbol_key))
M <- merge(pos, M, by = "symbol_key")
M$digit  <- sub("†", "", M$tier_shown)
M$dagger <- grepl("†", M$tier_shown)
stopifnot(!is.na(M$tier_published))
BASE <- 669.81; DW <- 0.556 * 8                                  # Arial digit advance at 8 pt
bg <- function(x) if (x > 251) "#fafafa" else "white"             # shaded 'SCR not confirmed' block starts at x ~ 251 pt

draw <- function() {
  for (i in seq_len(nrow(M))) with(M[i, ], {
    if (digit != as.character(tier_published)) {
      if (nzchar(f <- Sys.getenv("FIG_MASK_LOG"))) cat(x - 0.1, x - 0.1 + DW + 0.2, BASE - 6.2, BASE + 1.7, "\n", file = f, append = TRUE)
      rect_pt(x - 0.1, BASE - 6.2, DW + 0.2, 7.9, fill = bg(x), col = NA)
      text_pt(digit, x, BASE, 8)
    }
    if (dagger && DAGGER) { if (MIN6) text_pt("†", x + DW + 0.15 - 0.28, BASE - 3.0, 6) else text_pt("†", x + DW + 0.15, BASE - 3.0, 5) }
  })
  if (NO_K) {
    mask(310.5, 327.0, 686.0, 706.0)                               # label "K" (beside, not under, the panel-J axis title)
    mask(310.5, 453.2, 692.5, 858.0)                               # strips, legend, axes, boxes, points, x labels
  }
}
render_overlay(draw, REF, out)
write.table(M[order(M$x), c("symbol_key", "x", "tier_published", "tier_shown", "dagger")],
            sub("\\.pdf$", "_marks_used.tsv", out), sep = "\t", quote = FALSE, row.names = FALSE)
cat("written:", out, "\n")
