#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S29, part 2 (is Figure 2 a consequence of what the score contains?):
# Figure 2E, 2F, 2I and 2J redrawn with tiers from a composite score that leaves out the plotted quantity,
# next to the V06 tiers. Data: s29_rescore_without_components.R (re-tiering) + the unchanged
# 7_figures/main/fig2_panels.R run on each re-tiered table (control run = V06 Figure 2 data, byte-identical).
#   E  extension / 3'UTR length   tiers without (iv) extension length
#   F  GC content                 tiers without (v-vi) G/C-ending codons in CDS and extension
#   I  protein identity           tiers without (ix-x) stop codon conservation and (xiii-xiv) extension conservation
#   J  nucleotide identity        same as I
# Statistics as in Figure 2: two-sided Wilcoxon rank-sum test, each tier vs non-SCR genes (unadjusted).
# Fonts: 8 pt text, >= 6 pt ticks; stars smaller allowed.
#
# Usage: Rscript --vanilla s29_score_without_components_page.R <compute dir> <out dir> [conservation variants]
#   [conservation variants] = comma-separated variants shown in C/D (default noConservation_sizeMatched;
#   other variants only if computed by part 1)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) %in% 2:3)
CONS <- if (length(args) == 3) strsplit(args[3], ",")[[1]] else "noConservation_sizeMatched"
cd <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
TIER_COLS <- c("tier1" = "#5e3c99", "tier2" = "#b2abd2", "tier3" = "#fdb863", "tier4" = "#e66101", "non SCR" = "grey")
LEV <- names(TIER_COLS)
sizes <- read.delim(file.path(cd, "tier_sizes.tsv"))
VAR <- c(control = "V06 tiers (all 15 components)",
         noLength = "Tiers without extension length",
         noGC3CAI = "Tiers without G/C-ending codons and CAI",
         noConservation_sizeMatched = "Tiers without conservation components")
lab_var <- function(v) { s <- sizes[sizes$variant == v, ]
  sprintf("%s\n(max %d; tiers >= %s; n = %s)", VAR[[v]], s$score_max[1], gsub("/", " / ", s$boundaries[1]), paste(s$n, collapse = " / ")) }
rd <- function(v, p) read.delim(file.path(cd, "panels", v, paste0("fig2", p, "_data.tsv")), stringsAsFactors = FALSE)

th <- theme_classic(base_size = 8) +
  theme(axis.text = element_text(colour = "black", size = 6.5), axis.title = element_text(size = 8),
        strip.text = element_text(size = 8), strip.background = element_blank(), plot.title = element_text(size = 8, hjust = 0.5),
        legend.position = "none", plot.tag = element_text(size = 10, face = "bold"))
star <- function(p) ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS"))))

# ---- box/violin panels (E, F) with Wilcoxon vs non-SCR, as in Figure 2 ----
stats <- list()
box_panel <- function(d, v, panel, ylab, log = FALSE) {
  d$grp <- factor(d$grp, levels = LEV); d <- d[!is.na(d$y) & !is.na(d$grp), ]
  if (log) d <- d[d$y > 0, ]
  tr <- function(y) if (log) log10(y) else y
  st <- d %>% group_by(facet) %>% group_modify(function(x, k) {
    ref <- x$y[x$grp == "non SCR"]
    bind_rows(lapply(LEV[1:4], function(t) { y <- x$y[x$grp == t]
      data.frame(tier = t, n = length(y), median = median(y), median_nonSCR = median(ref),
                 p = if (length(y) > 0) wilcox.test(y, ref)$p.value else NA) })) }) %>% ungroup()
  stats[[paste(panel, v)]] <<- cbind(panel = panel, variant = v, st)
  top <- d %>% group_by(facet) %>% summarise(ymax = max(tr(y)), ymin = min(tr(y)), .groups = "drop")
  st <- st %>% left_join(top, "facet") %>% mutate(i = match(tier, LEV), rng = max(top$ymax) - min(top$ymin),
                                                  yb = ymax + rng * (0.04 + 0.1 * (4 - i)), lab = star(p))
  bt <- function(y) if (log) 10^y else y
  ns <- d %>% count(facet, grp)
  g <- ggplot(d, aes(grp, y)) +
    geom_violin(aes(fill = grp, colour = grp), trim = FALSE, alpha = 0.6, linewidth = 0.3) +
    geom_boxplot(aes(fill = grp), width = 0.45, outlier.shape = NA, linewidth = 0.3, colour = "black") +
    geom_segment(data = st, aes(x = i, xend = 5, y = bt(yb), yend = bt(yb)), linewidth = 0.25, inherit.aes = FALSE) +
    geom_text(data = st, aes(x = (i + 5) / 2, y = bt(yb + rng * 0.015), label = lab), size = 6 / .pt, vjust = 0,
              inherit.aes = FALSE) +
    facet_wrap(~facet, labeller = as_labeller(function(x) sub("3UTR", "3\u2032UTR", x))) + scale_fill_manual(values = TIER_COLS) + scale_colour_manual(values = TIER_COLS) +
    scale_x_discrete(labels = function(x) sub(" ", "\n", x)) + labs(x = NULL, y = ylab, title = lab_var(v)) + th + guides(fill = "none", colour = "none")
  if (log) g <- g + scale_y_log10(breaks = 10^(1:5), labels = function(x) parse(text = paste0("10^", log10(x))))
  g
}
E <- function(v) { d <- rd(v, "E"); box_panel(data.frame(grp = d$category, facet = d$group, y = d$utr_length), v, "E", "Length (nt)", log = TRUE) }
F <- function(v) { d <- rd(v, "F"); box_panel(data.frame(grp = d$tier_group, facet = d$group, y = d$gc), v, "F", "GC (%)") }

# ---- line panels (I, J) ----
line_panel <- function(v, p, ylab) {
  d <- rd(v, p); d$tier_group <- factor(d$tier_group, levels = LEV); d$region <- factor(d$region, levels = c("Canonical ORF", "Canonical 3UTR"))
  stats[[paste(p, v)]] <<- data.frame(panel = p, variant = v, d)
  ggplot(d, aes(position, median_identity, colour = tier_group, group = tier_group)) + geom_line(linewidth = 0.5) +
    facet_wrap(~region, scales = "free_x", labeller = as_labeller(c("Canonical ORF" = "Canonical ORF", "Canonical 3UTR" = "Downstream of stop"))) +
    scale_colour_manual(values = TIER_COLS, name = NULL) + labs(x = "Position relative to stop codon", y = ylab, title = lab_var(v)) + th +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2)))
}

rowE <- E("control") + E("noLength")
rowF <- F("control") + F("noGC3CAI")
rowI <- wrap_plots(lapply(c("control", CONS), line_panel, p = "I", ylab = "Mean amino acid identity"), nrow = 1)
rowJ <- wrap_plots(lapply(c("control", CONS), line_panel, p = "J", ylab = "Mean nucleotide identity"), nrow = 1)
p <- (rowE / rowF / rowI / rowJ) + plot_layout(heights = c(1.15, 1.15, 0.9, 0.9), guides = "collect") +
  plot_annotation(tag_levels = list(c("A", "", "B", "", "C", rep("", length(CONS)), "D", rep("", length(CONS))))) &
  theme(legend.position = "bottom", legend.text = element_text(size = 8), legend.key.height = unit(2, "mm"))

f <- file.path(out, "score_without_components")
W <- 7.2 * (1 + 0.5 * (length(CONS) - 1))
ggsave(paste0(f, ".pdf"), p, width = W, height = 9.4, device = cairo_pdf)
ggsave(paste0(f, ".png"), p, width = W, height = 9.4, dpi = 300)
st <- bind_rows(stats[grepl("^[EF] ", names(stats))])
write.table(st, file.path(out, "score_without_components_wilcoxon.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bind_rows(stats[grepl("^[IJ] ", names(stats))]), file.path(out, "score_without_components_identity_profiles.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
file.copy(file.path(cd, "tier_sizes.tsv"), file.path(out, "score_without_components_tier_sizes.tsv"), overwrite = TRUE)
writeLines(c(args, capture.output(sessionInfo())), file.path(out, "score_without_components_sessionInfo.txt"))
