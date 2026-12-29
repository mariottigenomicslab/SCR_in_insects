# Suppl. Fig. S46: coverage (lower bound) and drop-off (upper bound) thresholds of the Figure 5 SCR calls, one facet per extension-length
# group (curve of its representative length). Same figure as
# workflow/figures/fig5/fig5_two_block/4_S11_thresholds.R (file names keep "S11"). The threshold curves are recomputed here from
# the shipped reference observations (gam_reference.rds: weighted quantile regressions on natural splines of log extension FPKM
# and log extension length). They are the thresholds as applied (hybrid rule, DECISIONS S35 of the working project): fitted model
# inside the fitted FPKM range, FPKM held at the boundary below it, the fitted spline continued above it and never less strict than
# at the boundary; length held within the fitted range. The points (every candidate gene x sample with extension FPKM >= 0.1,
# whether it passed all single-sample criteria, and whether it was a reference observation) are shipped data
# (1_input_data/computed/figure5_calls.tar.gz, S46_points.tsv.gz), like the other Figure 5 calls.
# Usage: Rscript --vanilla s11_scr_call_thresholds_page.R <out_dir> <tag> <calls>
suppressMessages({library(data.table); library(splines); library(ggplot2); library(patchwork)})
a <- commandArgs(TRUE); stopifnot(length(a) == 3); out <- a[1]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- readRDS(file.path(a[3], "gam_reference.rds")); f <- r$f; sup <- r$sup
xE <- function(v) log(pmin(pmax(v, sup$E[1]), sup$E[2])); xL <- function(v) log(pmin(pmax(v, sup$L[1]), sup$L[2]))
kn <- function(x, df) quantile(x, seq(0, 1, length.out = df + 1))[2:df]
rE <- xE(f$expression); rL <- xL(f$length)
design <- function(lE, new) unname(cbind(1, ns(lE, knots = kn(rE, 3), Boundary.knots = log(sup$E)), ns(xL(new$length), knots = kn(rL, 3), Boundary.knots = log(sup$L))))
qrfit <- function(X, y, w, tau) { b <- lm.wfit(X, y, w)$coefficients
  for (eps in c(1e-2, 1e-3, 1e-4, 1e-5, 1e-6)) for (i in 1:300) { z <- w / (eps + abs(y - drop(X %*% b)))
      bn <- solve(crossprod(X * z, X), crossprod(X, z * y + (2 * tau - 1) * w)); done <- max(abs(bn - b)) < 1e-7; b <- bn; if (done) break }
  drop(b) }
n <- ave(rep(1, nrow(f)), f$gene_ID, FUN = sum); w <- (1 / n) / mean(1 / n)
bc <- qrfit(design(xE(f$expression), f), log(f$cov), w, .05); bd <- qrfit(design(xE(f$expression), f), log(f$drop + .001), w, .95)
covf <- function(X) pmin(exp(drop(X %*% bc)), 1); dropf <- function(X) pmax(exp(drop(X %*% bd)) - .001, 0)
gr <- CJ(length = c(60, 150, 450, 900), expression = exp(seq(log(.1), log(1000), length.out = 400)))
Xh <- design(xE(gr$expression), gr); gr[, `:=`(cov_clamp = covf(Xh), drop_clamp = dropf(Xh))]
up <- gr$expression > sup$E[2]; Xu <- design(log(gr$expression[up]), gr[up])
gr[, `:=`(cov = cov_clamp, drop = drop_clamp)]; gr[up, `:=`(cov = pmax(covf(Xu), cov_clamp), drop = pmin(dropf(Xu), drop_clamp))]
gr[, region := fifelse(expression < sup$E[1], "held at the boundary (below the fitted range)", fifelse(expression > sup$E[2], "extrapolated (above the fitted range)", "fitted range"))]
gr[, fitted := expression >= sup$E[1] & expression <= sup$E[2]]
fwrite(gr[, .(length, expression, cov, drop, cov_clamp, drop_clamp, region, fitted)], file.path(out, "S11_threshold_curves.tsv"), sep = "\t")

pts <- fread(file.path(a[3], "S46_points.tsv.gz")); stopifnot(sum(pts$used_for_fit) == nrow(f))
CLS <- c("Conserved SCR + passed all thresholds", "Conserved SCR + not passed", "non conserved SCR + passed all thresholds", "non conserved + not passed")
pts[, cls := factor(fifelse(conserved & passed, CLS[1], fifelse(conserved, CLS[2], fifelse(passed, CLS[3], CLS[4]))), CLS)]; pts[, fit := used_for_fit]
setorder(pts, -cls)   # faint classes first, passed on top
fwrite(pts[, .(points = .N, genes = uniqueN(gene_ID), used_for_fit = sum(fit)), by = cls][order(cls)], file.path(out, "S11_numbers.tsv"), sep = "\t")
COL <- setNames(c("darkgreen", "#B5DE00", "black", "grey80"), CLS); ALP <- setNames(c(1, .2, 1, .2), CLS)
# facets = extension-length groups, cut at the geometric midpoints between the four curve lengths (95, 260 and 636 nt); each facet shows the
# threshold curve for its representative length (60 / 150 / 450 / 900 nt); points are the observations whose own length falls in the group
CUT <- c(0, sqrt(60 * 150), sqrt(150 * 450), sqrt(450 * 900), Inf); REP <- c(60, 150, 450, 900)
LAB <- c("shorter than 95 nt (curve: 60 nt)", "95-260 nt (curve: 150 nt)", "260-636 nt (curve: 450 nt)", "longer than 636 nt (curve: 900 nt)")
pts[, grp := cut(length, CUT, labels = LAB, right = FALSE)]; gr[, grp := factor(LAB[match(length, REP)], LAB)]
fwrite(pts[, .(points = .N, used_for_fit = sum(fit), passed = sum(passed)), by = grp][order(grp)], file.path(out, "S11_length_groups.tsv"), sep = "\t")
p <- function(v, lab, ylim, by, last) ggplot(pts, aes(expression, .data[[v]])) +
  geom_vline(xintercept = sup$E, linetype = "dotted", colour = "grey40") +
  geom_point(data = pts[fit == FALSE], aes(colour = cls, alpha = cls), size = 1.3) +
  geom_point(data = pts[fit == TRUE], aes(fill = cls, alpha = cls, shape = "Used to fit the thresholds"), colour = "black", size = 1.3, stroke = .2) +
  geom_line(data = gr, aes(y = .data[[v]], group = length), colour = "darkred", linewidth = 1.1, alpha = .35) +
  geom_line(data = gr[fitted == TRUE], aes(y = .data[[v]], group = length), colour = "darkred", linewidth = 1.1) +
  facet_wrap(~grp, nrow = 1) +
  scale_x_log10(breaks = c(.1, 1, 10, 100, 1000), labels = c("0.1", "1", "10", "100", "1000")) +
  scale_y_continuous(breaks = seq(0, ylim, by), expand = expansion(mult = c(0, .02))) + coord_cartesian(ylim = c(0, ylim), xlim = c(.1, 1000)) +
  scale_colour_manual(values = COL, name = NULL) + scale_fill_manual(values = COL, guide = "none") + scale_alpha_manual(values = ALP, guide = "none") +
  scale_shape_manual(values = 21, name = NULL) +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(size = 4, alpha = 1)), shape = guide_legend(order = 2, override.aes = list(size = 3, fill = "grey60", alpha = 1))) +
  labs(x = if (last) "FPKM (SCR extension)" else NULL, y = lab) + theme_classic(base_size = 14) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11), panel.spacing = unit(.8, "lines"),
        axis.text.x = if (last) element_text() else element_blank(), axis.ticks.x = if (last) element_line() else element_blank())
pp <- p("cov", "% of nt with reads", .5, .1, FALSE) / p("drop", "Drop off", 3.5, .5, TRUE) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(out, paste0("S11_", a[2], ".pdf")), pp, width = 15, height = 8, device = cairo_pdf)
ggsave(file.path(out, paste0("S11_", a[2], ".png")), pp, width = 15, height = 8, dpi = 150)
cat("points", nrow(pts), "genes", uniqueN(pts$gene_ID), "| reference observations", nrow(f), "genes", uniqueN(f$gene_ID), "\n")
