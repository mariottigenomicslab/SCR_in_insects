# Supplementary Figure S37, drawing only: reads the tables written by 18_structure_active_inactive.R.
# Unit: gene (active gene = mean of its active elements; inactive gene = mean of all its elements). Text 8 pt, ticks 7 pt.
# (Older supplementary figures of this folder use older numbers; there is an unrelated old S37 = paper S49.)
# Usage: Rscript --vanilla 19_structure_figure.R <numbers_dir> <out_dir>
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
a19 <- commandArgs(TRUE); if (length(a19) != 2) stop("usage: Rscript 19_structure_figure.R <numbers_dir> <out_dir>")
base <- a19[1]; OUT <- a19[2]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
el   <- read.delim(file.path(base, "structure_fold_per_gene.tsv.gz"))        # one row per gene
pe   <- read.delim(file.path(base, "structure_positional_per_gene.tsv.gz"))
tst  <- read.delim(file.path(base, "structure_active_inactive_tests.tsv"))
scan <- read.delim(file.path(base, "structure_positional_scan.tsv"))
mot  <- read.delim(file.path(base, "motif_nested_gene_counts.tsv"))    # written by 18_structure_active_inactive.R

FS <- 8                                                     # text size (pt) at print size; ticks 7 pt
th <- theme_classic(base_size = FS, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = "black", size = FS - 1), axis.title = element_text(size = FS),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size = FS), legend.title = element_text(size = FS),
        plot.tag = element_text(size = FS + 2, face = "bold"))
GRP  <- c("Active", "Inactive")
COL  <- c(Active = "grey15", Inactive = "grey60")           # lines (Fig. 3D: selected hits dark)
FILL <- c(Active = "grey55", Inactive = "grey88"); BOX <- c(Active = "grey30", Inactive = "grey70")
stars <- function(p) ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < .05, "*", "n.s.")))
grp  <- function(a) factor(ifelse(a, "Active", "Inactive"), levels = GRP)

# ---- A: pairing probability along the element ----
sA <- bind_rows(
  scan %>% transmute(rel, g = "Active",   m = mean_active,   se = se_active,   n = n_active),
  scan %>% transmute(rel, g = "Inactive", m = mean_inactive, se = se_inactive, n = n_inactive)) %>%
  filter(rel %in% scan$rel[scan$n_active >= 10]) %>%       # same positions as the scan (>= 10 active genes)
  mutate(g = factor(g, levels = GRP), lo = pmax(0, m - 1.96 * se), hi = pmin(1, m + 1.96 * se))
nA <- c(Active = sum(el$gene_active), Inactive = sum(!el$gene_active))
labA <- sprintf("%s genes (n = %d)", GRP, nA[GRP])
sig <- scan %>% filter(!is.na(fdr_bh), fdr_bh < 0.05)   # positions significant after BH (Wilcoxon per position)
yT <- 1.02
pA <- ggplot(sA, aes(rel, m)) +
  annotate("rect", xmin = 12.5, xmax = 22.5, ymin = -Inf, ymax = Inf, fill = "grey92") +
  annotate("rect", xmin = 0.5, xmax = 3.5, ymin = -Inf, ymax = Inf, fill = "#F5A742", alpha = 0.45) +
  annotate("text", x = 2, y = -0.03, label = "stop", size = (FS - 1) / .pt, vjust = 1) +
  annotate("text", x = 17.5, y = -0.03, label = "+13 to +22", size = (FS - 1) / .pt, vjust = 1) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = g), alpha = 0.25, colour = NA) +
  geom_line(aes(colour = g), linewidth = 0.45) +
  geom_point(data = sig, aes(x = rel, y = yT), inherit.aes = FALSE, shape = 8, size = 0.6, stroke = 0.3) +
  scale_colour_manual(values = COL, labels = labA, name = NULL) + scale_fill_manual(values = COL, labels = labA, name = NULL) +
  scale_x_continuous(breaks = seq(-20, 60, 10), expand = expansion(mult = 0.01)) +
  scale_y_continuous(limits = c(-0.09, 1.04), breaks = seq(0, 1, 0.25), expand = expansion(0)) +
  labs(x = "Position relative to the stop codon (nt; +1 to +3 = stop)", y = "Base-pairing probability") +
  coord_cartesian(clip = "off") + th +
  theme(legend.position = "top", legend.justification = "left", legend.key.height = unit(2.6, "mm"),
        legend.key.width = unit(4, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

# ---- B, C: gene-level violins ----
violin <- function(var, test, ylab, digits) {
  d <- el %>% filter(!is.na(.data[[var]])) %>% mutate(g = grp(gene_active), y = .data[[var]])
  w <- tst[tst$test == test, ]; nn <- table(d$g)
  rng <- range(d$y); yt <- rng[2] + 0.06 * diff(rng)
  ggplot(d, aes(g, y)) +
    geom_violin(aes(fill = g), colour = "grey25", linewidth = 0.3, scale = "width", width = 0.85) +
    geom_jitter(position = position_jitter(width = 0.12, seed = 20261217), size = 0.25, alpha = 0.35, colour = "black", stroke = 0) +
    geom_boxplot(aes(fill = paste0(g, "_box"), group = g), width = 0.18, outlier.shape = NA, linewidth = 0.3, colour = "black", alpha = 0.85) +
    scale_fill_manual(values = c(FILL, setNames(BOX, paste0(names(BOX), "_box"))), guide = "none") +
    scale_x_discrete(labels = sprintf("%s\n(n = %d)", GRP, nn[GRP])) +
    scale_y_continuous(breaks = function(l) Filter(function(b) b <= rng[2] + 0.02 * diff(rng), scales::breaks_pretty(5)(l)),
                       expand = expansion(mult = c(0.03, 0.12))) +
    annotate("segment", x = 1, xend = 2, y = yt, yend = yt, linewidth = 0.3) +
    annotate("text", x = 1.5, y = yt + 0.015 * diff(rng), label = stars(w$p_gene_level), size = FS / .pt, vjust = 0) +
    labs(x = NULL, y = ylab) + th }
pB <- violin("bpp_13_22", "T3_pairing_prob_13_22", "Mean base-pairing probability\n(+13 to +22)")
pC <- violin("mfe", "T1_mfe", "Minimum free energy\n(kcal/mol)")

# ---- D: stop codon context, nested motifs (gene level) ----
MOT <- c(C4 = "C", CA = "CA", CARYY = "CARYY", CARYYA = "CARYYA")
dD <- bind_rows(
  mot %>% filter(motif %in% names(MOT)) %>% transmute(motif, g = "Active", k = active_with, n = active_genes, p = fisher_p),
  mot %>% filter(motif %in% names(MOT)) %>% transmute(motif, g = "Inactive", k = inactive_with, n = inactive_genes, p = fisher_p)) %>%
  mutate(pct = 100 * k / n, g = factor(g, levels = GRP), m = factor(MOT[motif], levels = MOT))
sD <- dD %>% group_by(m) %>% summarise(y = max(pct) + 7, p = first(p), .groups = "drop")
pD <- ggplot(dD, aes(m, pct, fill = g)) +
  geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = k, y = pct + 1), position = position_dodge(0.8), vjust = 0, size = (FS - 2) / .pt) +
  geom_text(data = sD, aes(m, y, label = stars(p)), inherit.aes = FALSE, size = FS / .pt, vjust = 0) +
  scale_fill_manual(values = c(Active = "grey20", Inactive = "grey85"),
                    labels = sprintf("%s genes (n = %d)", GRP, c(dD$n[dD$g == "Active"][1], dD$n[dD$g == "Inactive"][1])), name = NULL) +
  scale_y_continuous(limits = c(0, 80), breaks = seq(0, 80, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Stop codon context (from +4)", y = "Genes with motif (%)") + th +
  guides(fill = guide_legend(ncol = 1)) +
  theme(legend.position = "top", legend.justification = "right", legend.key.size = unit(2.6, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

fig <- pA / (pB + pC + pD + plot_layout(widths = c(1, 1, 1.35))) + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUT, "S37_structure_active_inactive.pdf"), fig, width = 7.0, height = 5.0, device = cairo_pdf, bg = "white")
ggsave(file.path(OUT, "S37_structure_active_inactive.png"), fig, width = 7.0, height = 5.0, dpi = 600, bg = "white")
write.table(dD, file.path(OUT, "S37_panelD_motif_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sA, file.path(OUT, "S37_structure_active_inactive_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "S37_sessionInfo.txt"))
print(tst[, c("test", "p_gene_level", "p_element_level")])
