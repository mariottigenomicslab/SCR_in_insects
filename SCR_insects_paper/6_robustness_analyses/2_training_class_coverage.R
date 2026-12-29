#!/usr/bin/env Rscript
# =============================================================================
# Is the negative training class confounded with expression?
# Supplementary Figures S05/S07 (metagene incl. the training classes) and S06 (gene-level CDS vs extension coverage of
# the two training classes), for any analysis version.
# Category: analysis of the revised paper (plotting + tests only; figure data from r03_training_class_metagene.py and the
# version's c05 feature table).
#
# S05/S07  5 windows as Fig. 1F (start / 30 nt before + after 1st stop / 24 nt before + 30 nt after 2nd stop), groups
#       Conserved SCR (training positives), Ultrastop (training negatives), Tier 1,2, Tier 3,4, non SCR. Ultrastop has
#       no 2nd-stop window (n = 0), as in Fig. 1F. Fig. 1F colours kept; conserved SCR added in green.
# S06  mean Ribo-seq coverage of the canonical CDS (mean_coverage_main) and of the extension (mean_coverage_second)
#       per training gene (the genes the classifiers were trained on, training_genes.tsv), log10 axis, violin + box
#       (whiskers 1.5 IQR) + points, two-sided Wilcoxon rank-sum test. Optional 6th argument: a gene_sets.tsv with ALL
#       labelled genes (role training, label conserved_SCR / ultrastop) -> the same test on all of them incl. genes
#       without extension reads (table only; zero coverage cannot be drawn on a log axis).
# Env R03_METAGENE_ONLY=1: only S05/S07, from a --training-only metagene table (r03_training_class_metagene.py --match gene
#   --training-only) -> S07_metagene_training_only.{pdf,png}; ultrastop dropped from the 2nd-stop window (no extension
#   by definition; the few genes there have one only in another isoform), as in Fig. 1F.
# Provenance (release): copy of the working project's workflow/figures/r03_training_class_coverage.R; the only change:
#   a first argument "-" skips S05/S07 (S06 and its tests need only the feature table and the training genes).
# Usage: Rscript --vanilla 6_robustness_analyses/2_training_class_coverage.R <figure_data_S05_metagene.tsv | ->
#          <feature_table.tsv> <training_genes.tsv> <out_dir> <version label> [gene_sets.tsv]
# Outputs (out_dir): S05_metagene_training_classes.{pdf,png}, S06_training_class_coverage.{pdf,png},
#          figure_data_S06_coverage.tsv, S06_wilcoxon.tsv, sessionInfo_r03.txt
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(cowplot) })
a <- commandArgs(TRUE); stopifnot(length(a) %in% 5:6)
out <- a[4]; lab <- a[5]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
MONLY <- Sys.getenv("R03_METAGENE_ONLY") == "1"
BNAME <- if (MONLY) Sys.getenv("R03_BNAME", "S07_metagene_training_only") else "S05_metagene_training_classes"
for (f in if (MONLY) paste0(BNAME, ".pdf") else c(paste0(BNAME, ".pdf"), "S06_training_class_coverage.pdf"))
  if (file.exists(file.path(out, f))) stop("exists, refusing to overwrite: ", file.path(out, f))
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
TS <- 9

# ---- S05/S07 ---------------------------------------------------------------------------------------------------------
if (a[1] != "-") {   # release: "-" as first argument = S06 only (metagene table not available yet)
win <- c(UTR5 = "around start", CDS = "30 nt before first stop", UTR3_first = "30 nt after first stop",
         UTR3_last = "24 nt before second stop", region_after_stop = "30 nt after second stop")
grp <- c("Conserved SCR", "Ultrastop", "Ultrastop (expression-weighted)", "Tier 1,2", "Tier 3,4", "non SCR")
cols <- setNames(c("#1B9E77", "#AB0202", "#AB0202", "#5e3c99", "#e66101", "darkgrey"), grp)
ltys <- setNames(c("solid", "solid", "22", "solid", "solid", "solid"), grp)   # weighted ultrastop dashed
m <- read.delim(a[1], check.names = FALSE) %>% filter(n_transcripts > 0) %>%
  filter(!(MONLY & grepl("^Ultrastop", group) & window == "UTR3_last")) %>%
  mutate(region = factor(win[window], levels = win), group = factor(group, levels = grp))
grp <- intersect(grp, unique(as.character(m$group))); cols <- cols[grp]; ltys <- ltys[grp]; m$group <- factor(m$group, levels = grp)
nlab <- m %>% filter(window == "CDS") %>% distinct(group, n_transcripts)
labs_n <- setNames(paste0(nlab$group, " (n = ", nlab$n_transcripts, ")"), as.character(nlab$group))
y3 <- c(0, max(m$density[m$window %in% c("UTR3_first", "UTR3_last", "region_after_stop")]) * 1.05)
panels <- lapply(levels(m$region), function(r) {
  p <- ggplot(filter(m, region == r), aes(position, density, colour = group, linetype = group)) + geom_line(linewidth = 0.8, alpha = 0.85) +
    scale_linetype_manual(values = ltys, labels = labs_n, drop = FALSE) +
    facet_wrap(~region) + scale_colour_manual(values = cols, labels = labs_n, drop = FALSE) +
    labs(x = "Position (nt)", y = if (r == win[["UTR5"]]) "Mean Ribo-seq density" else NULL, colour = NULL, linetype = NULL) +
    theme_classic(base_size = TS) + theme(legend.position = "none")
  if (!r %in% win[c("UTR5", "CDS")]) p <- p + coord_cartesian(ylim = y3)   # 3' windows share one y-range (as Fig. 1F)
  p
})
leg <- get_legend(panels[[1]] + theme(legend.position = "bottom", legend.key.width = unit(24, "pt")) +
                    guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)))
pB <- plot_grid(plot_grid(plotlist = panels, nrow = 1), leg, ncol = 1, rel_heights = c(5, 1))
ttl <- if (MONLY) "Ribo-seq metagene of the classifier training genes" else "Ribo-seq metagene by gene group"
pB <- plot_grid(ggdraw() + draw_label(paste0(ttl, " (", lab, "; ", unique(m$n_samples),
                " libraries, GSE99920 excluded as in Fig. 1F)"), size = TS + 1, x = 0.01, hjust = 0), pB, ncol = 1, rel_heights = c(0.08, 1))
ggsave(file.path(out, paste0(BNAME, ".pdf")), pB, width = 13, height = 3.6, bg = "white")
ggsave(file.path(out, paste0(BNAME, ".png")), pB, width = 13, height = 3.6, dpi = 200, bg = "white")
w(m, paste0(BNAME, "_plotted.tsv"))
}
if (MONLY) { writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_r03.txt")); quit(save = "no") }

# ---- S06 ---------------------------------------------------------------------------------------------------------
ft <- read.delim(a[2]); ft <- ft[!duplicated(ft$gene_ID), c("gene_ID", "mean_coverage_main", "mean_coverage_second")]
tr <- read.delim(a[3]) %>% mutate(class = ifelse(class == "YES", "Conserved SCR", "Ultrastop"))
d <- inner_join(tr[, c("gene_ID", "class")], ft, by = "gene_ID")
stopifnot(nrow(d) == nrow(tr))
d <- d %>% pivot_longer(c(mean_coverage_main, mean_coverage_second), names_to = "region", values_to = "coverage") %>%
  mutate(region = factor(ifelse(region == "mean_coverage_main", "Canonical CDS", "SCR extension"),
                         levels = c("Canonical CDS", "SCR extension")),
         class = factor(class, levels = c("Ultrastop", "Conserved SCR")))
w(d, "figure_data_S06_coverage.tsv")
test <- function(dd, set) dd %>% group_by(region) %>% summarise(
  gene_set = set, n_ultrastop = sum(class == "Ultrastop"), n_conserved_SCR = sum(class == "Conserved SCR"),
  median_ultrastop = signif(median(coverage[class == "Ultrastop"]), 4),
  median_conserved_SCR = signif(median(coverage[class == "Conserved SCR"]), 4),
  zero_ultrastop = sum(coverage[class == "Ultrastop"] == 0), zero_conserved_SCR = sum(coverage[class == "Conserved SCR"] == 0),
  wilcox_p = signif(wilcox.test(coverage[class == "Ultrastop"], coverage[class == "Conserved SCR"])$p.value, 3), .groups = "drop")
res <- test(d, "training genes (classifier input)")
if (length(a) == 6) {
  gs <- read.delim(a[6]) %>% filter(role == "training") %>%
    transmute(gene_ID, class = factor(ifelse(label == "conserved_SCR", "Conserved SCR", "Ultrastop"), levels = levels(d$class)))
  d2 <- inner_join(gs, ft, by = "gene_ID") %>% pivot_longer(-c(gene_ID, class), names_to = "region", values_to = "coverage") %>%
    mutate(region = factor(ifelse(region == "mean_coverage_main", "Canonical CDS", "SCR extension"), levels = levels(d$region)))
  res <- bind_rows(res, test(d2, "all labelled genes (incl. no extension reads)"))
}
w(res, "S06_wilcoxon.tsv"); print(as.data.frame(res))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s.")))
ann <- res %>% filter(gene_set == "training genes (classifier input)") %>% mutate(lab = stars(wilcox_p))
ymax <- max(d$coverage[d$coverage > 0])
xl <- setNames(paste0(levels(d$class), "\n(n = ", c(ann$n_ultrastop[1], ann$n_conserved_SCR[1]), ")"), levels(d$class))
pC <- ggplot(filter(d, coverage > 0), aes(class, coverage, fill = class)) +
  geom_violin(scale = "width", alpha = 0.5, colour = NA) +
  geom_jitter(position = position_jitter(width = 0.15, seed = 20261204), size = 0.3, alpha = 0.35, colour = "grey20") +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_text(data = ann, aes(x = 1.5, y = ymax * 3, label = lab), inherit.aes = FALSE, size = TS / 2.5) +
  facet_wrap(~region) + scale_y_log10() + scale_x_discrete(labels = xl) +
  scale_fill_manual(values = c(Ultrastop = "#AB0202", `Conserved SCR` = "#1B9E77"), guide = "none") +
  labs(x = NULL, y = "Mean Ribo-seq coverage (log10)",
       title = paste0("Training classes (", lab, "): CDS vs extension coverage; two-sided Wilcoxon rank-sum")) +
  theme_classic(base_size = TS) + theme(plot.title = element_text(size = TS))
ggsave(file.path(out, "S06_training_class_coverage.pdf"), pC, width = 6.5, height = 4, bg = "white")
ggsave(file.path(out, "S06_training_class_coverage.png"), pC, width = 6.5, height = 4, dpi = 200, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_r03.txt"))
message("R03 done: ", out)
