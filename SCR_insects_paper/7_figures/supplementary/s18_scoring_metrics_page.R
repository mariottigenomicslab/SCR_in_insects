#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S5 (manuscript layout): metrics used for SCR scoring, by tier.
# Category: figure regeneration for any analysis version (faithful port; plotting only, statistics recomputed).
#
# Port of final_paper_figures.Rmd l.866-896 (data) and l.1117-1275 (plots); caption docs/manuscript/media-1.pdf p.5.
#   groups  tiers of ALL scored candidates (conserved genes included), as in Figure 1E:
#           published 15-point score final_score >= 12 / 8 / 4; runs whose T3 carries score_max supply tier_group.
#   top left   mean_spanning_stop_codon ("Reads (psite = stop)"), ylim 10, offset 1
#   top right  mean_spanning_stop_codon_in_frame, ylim 5, offset 1
#   bottom left fold_change ("second stop peak"), ylim 10, offset 1
#              violin + boxplot, values above the 95th percentile trimmed per tier, two-sided Wilcoxon vs tier4
#              (geom_signif, textsize 4); clip on (notebook clip off + manual cropping)
#   bottom right percentage_of_GC_codons, canonical CDS vs SCR extension paired violins (Figure 1E style)
#   Notebook size 12 x 8 in; the "Canonical CDS / SCR extension" key was added on the page, drawn here in R.
# Usage: Rscript --vanilla workflow/figures/suppl/s18_scoring_metrics_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S18_<tag>.pdf/.png, S18_data.tsv, S18_medians.tsv, S18_numbers.tsv, S18_sessionInfo.txt
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 6.7 in, canvas 12 in -> minimum 14.3 pt on the canvas.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggsignif); library(ggnewscale); library(gridExtra) })
pdf(NULL)   # ggplotGrob/arrangeGrob need a device; without this R writes a stray Rplots.pdf
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S18_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
nums <- list(); note <- function(panel, item, value) nums[[length(nums) + 1]] <<- data.frame(panel, item, value = as.character(value))

sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
from_table <- "score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))
if (!from_table) sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2",
                                            sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
note("all", "tiers_from", if (from_table) "T3 tier_group" else "final_score 12/8/4")
df <- sc %>% filter(how_many_models_predicted != 0) %>% mutate(final_score_group = factor(tier_group, levels = paste0("tier", 1:4)))
for (t in levels(df$final_score_group)) note("all", paste0("n ", t), sum(df$final_score_group == t))
tier_cols <- c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "grey")

trim_outliers <- function(data, value_col, group_col = "final_score_group", lower = 0, upper = 0.95) {
  data %>% group_by(.data[[group_col]]) %>%
    mutate(q_low = quantile(.data[[value_col]], lower, na.rm = TRUE), q_high = quantile(.data[[value_col]], upper, na.rm = TRUE)) %>%
    ungroup() %>% filter(.data[[value_col]] >= q_low, .data[[value_col]] <= q_high)
}
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS.")))
make_violin <- function(dat, y, ylab, cc, offset) {
  ct <- theme_classic(base_size = 24) + theme(panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA), axis.text = element_text(color = "black"), legend.position = "none")
  dtrim <- trim_outliers(dat, y); lv <- levels(dtrim$final_score_group)
  comps <- lapply(lv[lv != "tier4"], function(x) c("tier4", x))
  for (cp in comps) {
    p <- wilcox.test(dtrim[[y]][dtrim$final_score_group == cp[1]], dtrim[[y]][dtrim$final_score_group == cp[2]])$p.value
    note(y, paste0("tier4 vs ", cp[2]), sprintf("%s (p=%.3g)", stars(p), p))
  }
  for (t in lv) note(y, paste0("median ", t), signif(median(dtrim[[y]][dtrim$final_score_group == t], na.rm = TRUE), 4))
  top <- if (cc == 0) max(dtrim[[y]], na.rm = TRUE) + offset else min(cc, max(dtrim[[y]], na.rm = TRUE)) + offset
  bp <- ggplot(dtrim, aes(x = final_score_group, y = .data[[y]], fill = final_score_group, color = final_score_group)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.8, color = "black") +
    scale_fill_manual(values = tier_cols, guide = "none") + scale_color_manual(values = tier_cols, guide = "none") +
    labs(x = NULL, y = ylab) + ct +
    geom_signif(comparisons = comps, map_signif_level = TRUE, y_position = seq(top * 0.7, top * 0.9, length.out = length(comps)),
                test = wilcox.test, tip_length = 0.01, colour = "black", textsize = 5.2)
  # notebook: clip = "off" (violins spill past the axes and were cropped by hand); "on" gives the published look directly
  if (cc == 0) bp else bp + coord_cartesian(ylim = c(0, top * 1.2), clip = "on")
}
pA <- make_violin(df, "mean_spanning_stop_codon", "Reads (psite = stop)", 10, 1)
pB <- make_violin(df, "mean_spanning_stop_codon_in_frame", "Reads (psite = stop) \n in frame", 5, 1)
pC <- make_violin(df, "fold_change", "second stop peak", 10, 1)

dl <- df %>% pivot_longer(cols = c("percentage_of_GC_codons.main", "percentage_of_GC_codons.second"), names_to = c("metric", "orf"),
                          names_pattern = "(.+)[\\._](main|second)$", values_to = "value") %>%
  mutate(orf = factor(ifelse(orf == "main", "Canonical", "SCR extension"), levels = c("Canonical", "SCR extension")))
med <- dl %>% group_by(orf, final_score_group) %>% summarise(n = sum(!is.na(value)), median = round(median(value, na.rm = TRUE), 2), .groups = "drop")
w(med, "S18_medians.tsv")
bg <- dl %>% distinct(final_score_group, orf) %>% mutate(x = as.numeric(final_score_group),
  xmin = ifelse(orf == "Canonical", x - 0.5, x), xmax = ifelse(orf == "Canonical", x, x + 0.5), ymin = -Inf, ymax = Inf, bg = orf)
pD <- ggplot(dl, aes(x = final_score_group, y = value, group = interaction(final_score_group, orf))) +
  geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = bg), inherit.aes = FALSE, alpha = 0.4, color = "black") +
  scale_fill_manual(values = c(Canonical = "grey", `SCR extension` = "grey25"), labels = c("Canonical CDS", "SCR extension"), name = NULL) +
  new_scale_fill() +
  geom_violin(aes(fill = final_score_group), position = position_dodge(width = 1), width = 1, trim = TRUE, color = "black", linewidth = 0.5) +
  geom_boxplot(aes(fill = final_score_group), position = position_dodge(width = 1), width = 0.25, outlier.size = 0.5, alpha = 0.6,
               color = "black", linewidth = 0.4) +
  scale_fill_manual(values = tier_cols, guide = "none") + labs(x = "", y = "% of codons with 3G/C") +
  theme_classic(base_size = 24) + theme(axis.text = element_text(colour = "black"), axis.title.y = element_text(margin = margin(r = 5)),
    plot.margin = margin(0, 0, 0, 0), legend.position = "bottom", legend.text = element_text(size = 18), legend.margin = margin(0, 0, 0, 0))

w(df %>% select(gene_ID, transcript_id, final_score_group, mean_spanning_stop_codon, mean_spanning_stop_codon_in_frame, fold_change,
                percentage_of_GC_codons.main, percentage_of_GC_codons.second), "S18_data.tsv")
clip <- function(p) { g <- ggplotGrob(p); g$layout$clip[g$layout$name == "panel"] <- "on"; g }
fig <- arrangeGrob(arrangeGrob(clip(pA), clip(pB + theme(axis.title.x = element_blank())), ncol = 2),
                   arrangeGrob(clip(pC), ggplotGrob(pD), ncol = 2), ncol = 1)
ggsave(page, fig, width = 12, height = 8)
ggsave(sub("\\.pdf$", ".png", page), fig, width = 12, height = 8, dpi = 150)
w(bind_rows(nums), "S18_numbers.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "S18_sessionInfo.txt"))
message("S5 written to ", out)
