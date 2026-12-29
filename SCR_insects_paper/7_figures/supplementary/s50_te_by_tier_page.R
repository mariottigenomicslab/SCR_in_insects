#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S50: translation efficiency (TE = Ribo-seq / RNA-seq) per gene in SCR+ and SCR- samples, tiers 1
# and 2, for three Ribo-seq regions: last 9 nt of the canonical CDS | -30..+30 nt around the stop | canonical CDS.
# Category: figure regeneration for any analysis version.
# Source: TE_calculation.R (the authors' original analysis script, not part of this release) (read with user approval 2026-12-04; not copied):
#   canonical CDS panel  l.1140-1343: TE per gene x paired sample = main-ORF Ribo FPKM / RNA FPKM (TE_with_SCR, same table
#                        as Fig. 5 / S36: workflow/figures/fig5_v1/fig5_te_table.R); SCR status from the Fig. 5 heatmap
#                        matrix (1 = not expressed: dropped; 2 = SCR-; 10 = SCR+); per gene and status mean(log2(TE + 1e-6));
#                        5-95 % trimming per group; geom_signif Wilcoxon tier1 SCR+ vs SCR-, tier2 SCR+ vs SCR-.
#   last-nt panel        l.3226-3572: stop-window P-site counts (relative position < 0) summed / (RNA FPKM + 1), + 1e-7,
#                        log2, per gene mean; same grouping/trimming/test. Needs a region table (see <region_tsv>).
#   around-stop panel    l.540-1000 ("region 30nt near stop codon"): -30..+30 nt Ribo counts / RNA. Needs a region table.
# Tier labels follow the version (V05: 12/9/6 as in its TE_with_SCR.tsv).
# Usage: Rscript --vanilla s50_te_by_tier_page.R <TE_with_SCR.tsv> <out_dir> <tag> [<region_te.tsv>]
#   region_te.tsv (optional): gene_ID, transcript_id, sample, panel ("last9" | "around_stop"), log2_te, SCR_detected, tier_group
# Print width 6.7 in; canvas 12 x 5.2 in -> minimum 14.3 pt; all text >= 15 pt (published base 24 on 6 x 6 per panel).
# Outputs (never overwritten): S50_<tag>.pdf/.png, S50_per_gene.tsv, S50_wilcoxon.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(ggsignif); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) %in% 3:4); te_f <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S50_", tag, ".pdf")); if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
LV <- c("tier1.SCR+", "tier1.SCR-", "tier2.SCR+", "tier2.SCR-")
cols <- setNames(c("#5e3c99", "darkgrey", "#b2abd2", "grey"), LV)
grp <- function(d) d %>% filter(SCR_detected != 1, tier_group %in% c("tier1", "tier2")) %>%
  mutate(SCR_group = ifelse(SCR_detected == 10, "SCR+", "SCR-"), final_score_group = factor(paste(tier_group, SCR_group, sep = "."), levels = LV))
trim <- function(d) d %>% group_by(final_score_group) %>%
  filter(value >= quantile(value, 0.05, na.rm = TRUE), value <= quantile(value, 0.95, na.rm = TRUE)) %>% ungroup()
te <- read.delim(te_f) %>% filter(orf == "main_orf") %>% grp()
per_gene <- list(cds = te %>% group_by(gene_ID, transcript_id, final_score_group) %>%       # l.1210-1216
                   summarise(value = mean(log2(TE + 0.000001), na.rm = TRUE), n_samples = n(), .groups = "drop"))
if (length(args) == 4) {
  rg <- read.delim(args[4]) %>% grp()
  for (pn in c("last9", "around_stop")) per_gene[[pn]] <- rg %>% filter(panel == pn) %>%
    group_by(gene_ID, transcript_id, final_score_group) %>% summarise(value = mean(log2_te, na.rm = TRUE), n_samples = n(), .groups = "drop")
}
TITLE <- c(last9 = "Last 9 nt of canonical CDS", around_stop = "-30 ... +30 nt around stop", cds = "canonical CDS")
YLAB <- c(last9 = "log2(TE = Ribo / RNA + 1e-7)", around_stop = "log2(TE = Ribo / RNA + 1e-6)", cds = "log2(TE = Ribo / RNA + 1e-6)")
stats <- list(); plots <- list()
for (pn in intersect(c("last9", "around_stop", "cds"), names(per_gene))) {
  dt <- trim(per_gene[[pn]])
  for (t in c("tier1", "tier2")) {
    a <- dt$value[dt$final_score_group == paste0(t, ".SCR+")]; b <- dt$value[dt$final_score_group == paste0(t, ".SCR-")]
    stats[[length(stats) + 1]] <- data.frame(panel = pn, tier = t, n_SCRplus = length(a), n_SCRminus = length(b),
      median_SCRplus = median(a), median_SCRminus = median(b), p = wilcox.test(a, b)$p.value)
  }
  plots[[pn]] <- ggplot(dt, aes(final_score_group, value, fill = final_score_group, colour = final_score_group)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.6, colour = "black") +
    geom_signif(comparisons = list(LV[1:2], LV[3:4]), map_signif_level = TRUE, test = wilcox.test, tip_length = 0.01,
                textsize = 5.3, colour = "black") +
    scale_x_discrete(labels = function(x) sub("\\.", "\n", x)) + scale_fill_manual(values = cols) + scale_colour_manual(values = cols) +
    labs(x = NULL, y = YLAB[pn], title = TITLE[pn]) + theme_classic(base_size = 15) +
    theme(legend.position = "none", axis.text = element_text(colour = "black", size = 15), plot.title = element_text(hjust = 0.5, size = 16))
  per_gene[[pn]]$panel <- pn
}
write.table(bind_rows(per_gene), file.path(out, "S50_per_gene.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bind_rows(stats), file.path(out, "S50_wilcoxon.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pg <- wrap_plots(plots, nrow = 1)
W <- 4 * length(plots)
ggsave(page, pg, width = W, height = 5.2, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", page), pg, width = W, height = 5.2, dpi = 150)
message("S50 written to ", out, " (panels: ", paste(names(plots), collapse = ", "), ")")
