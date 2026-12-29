#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figures S25, S27, S28: Ribo-seq density over whole transcript regions (5'UTR, CDS, 3'UTR) vs local
# windows, per tier group and nuclease (MNase, RNase I).
# Category: figure regeneration for any analysis version (data: workflow/scripts/c10_regions.py + c10_regions_groups.py,
# corrected processing, user decision 2026-12-04).
# Port of final_paper_figures.Rmd (v1):
#   groups  l.8586-8604 / 9191-9220: joined BY GENE (gene_ID of the metagene GTF); tier_group of the scored table (>= 1 model; 12/8/4, or the T3 tier_group when the
#           table has score_max), ultra stop = all transcripts of the ultrastop feature table (overrides the tier),
#           every other quantified transcript = non SCR.
#   S25     l.9360-9616 make_violin_another (violin + box, outliers trimmed per group at the 95th percentile across whole
#           and window values of one region, paired two-sided Wilcoxon window vs whole). The published page shows the
#           first window only (5'UTR last 24 nt, CDS first 24 nt, 3'UTR first 30 nt) -> w1 here ("win." on the axis); y axis 0-0.1 as published
#           (data above 0.1 are clipped by the view, not removed).
#   S27     l.9238-9357 medians per tier of the whole-region means (x) and the w1-w3 window means (y); dashed identity;
#           axis limits as published (0-0.022; 3'UTR 0-0.002) unless the data exceed them. Panel A = schematic (redrawn).
#   S28     l.9686-9773 log10 whole-region means, lm per tier (geom_smooth), side densities for tier1 and non SCR (ggside);
#           the published page adds per-tier slope and Pearson r tables -> computed here (S28_slopes.tsv) and drawn.
# Print width 6.7 in: canvases 10 x 13 (S25), 9 x 12.5 (S27), 9 x 13 (S28) -> minimum font 12 / 10.7 / 10.7 pt; all >= 13 pt.
# Usage: Rscript --vanilla s25_s27_s28_region_density_pages.R <regions_by_nuclease.tsv> <scored_T3.tsv> <ultrastop.tsv> <out_dir> <tag>
# Outputs (never overwritten): S25_/S27_/S28_<tag>.pdf/.png, S25_wilcoxon.tsv, S27_medians.tsv, S28_slopes.tsv, S25_S28_group_sizes.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggside) })
args <- commandArgs(TRUE); stopifnot(length(args) == 5)
reg_f <- args[1]; sc_f <- args[2]; us_f <- args[3]; out <- args[4]; tag <- args[5]
pages <- file.path(out, paste0(c("S25_", "S27_", "S28_"), tag, ".pdf"))
if (any(file.exists(pages))) stop("exists, refusing to overwrite")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
GL <- c("tier1", "tier2", "tier3", "tier4", "ultra stop", "non SCR")
tier_cols <- setNames(c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "#AB0202", "grey"), GL)

sc <- read.delim(sc_f, stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
sc <- sc[sc$how_many_models_predicted != 0, c("gene_ID", "tier_group")]   # v1 joins by gene_ID (metagene GTF isoform differs)
ultra <- unique(read.delim(us_f)$transcript_id)
d <- read.delim(reg_f) %>% left_join(sc, by = "gene_ID") %>%
  mutate(grp = factor(case_when(transcript_id %in% ultra ~ "ultra stop", is.na(tier_group) ~ "non SCR", TRUE ~ tier_group), levels = GL),
         nuclease = factor(recode(nuclease, RNaseI = "RNase I"), levels = c("MNase", "RNase I")))
wt(d %>% count(nuclease, grp), "S25_S28_group_sizes.tsv")
brk <- function(x) gsub(" ", "\n", x)                     # two-line strip labels (ultra\nstop, non\nSCR) as published

# ---------------- S25 ----------------
feat <- list("5'UTR" = c("mean_5UTR", "mean_UTR5_last24_w1"), "CDS" = c("mean_CDS", "mean_CDS_first24_w1"),
             "3'UTR" = c("mean_3UTR", "mean_UTR3_first30_w1"))
YMAX <- 0.1
s12 <- lapply(names(feat), function(fn) {
  x <- d %>% transmute(transcript_id, nuclease, grp, whole = .data[[feat[[fn]][1]]], window = .data[[feat[[fn]][2]]]) %>%
    pivot_longer(c(whole, window), names_to = "part", values_to = "value") %>% filter(!is.na(value)) %>%
    group_by(grp) %>% filter(value <= quantile(value, 0.95, na.rm = TRUE)) %>% ungroup() %>%     # trim_outliers(lower 0, upper 0.95)
    mutate(part = factor(part, levels = c("whole", "window")))
  pw <- x %>% pivot_wider(names_from = part, values_from = value) %>% filter(!is.na(whole), !is.na(window)) %>%
    group_by(nuclease, grp) %>%
    summarise(n_pairs = n(), median_whole = median(whole), median_window = median(window),
              p = if (n() < 5) NA_real_ else suppressWarnings(wilcox.test(window, whole, paired = TRUE)$p.value), .groups = "drop") %>%
    mutate(region = fn, label = case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))
  g <- ggplot(x, aes(part, value, fill = grp, colour = grp)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.6, colour = "black") +
    geom_segment(data = pw, aes(x = 1, xend = 2, y = YMAX * 0.82, yend = YMAX * 0.82), inherit.aes = FALSE, linewidth = 0.4) +
    geom_segment(data = pw, aes(x = 1, xend = 1, y = YMAX * 0.79, yend = YMAX * 0.82), inherit.aes = FALSE, linewidth = 0.4) +
    geom_segment(data = pw, aes(x = 2, xend = 2, y = YMAX * 0.79, yend = YMAX * 0.82), inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = pw, aes(x = 1.5, y = YMAX * 0.9, label = label), inherit.aes = FALSE, size = 4.8) +
    facet_grid(grp ~ nuclease, labeller = labeller(grp = brk)) +
    scale_fill_manual(values = tier_cols, guide = "none") + scale_colour_manual(values = tier_cols, guide = "none") +
    scale_x_discrete(labels = c(whole = "whole", window = "win.")) +
    scale_y_continuous(breaks = c(0, 0.025, 0.05, 0.075, 0.1), labels = function(v) format(v, scientific = FALSE, drop0trailing = TRUE)) +
    coord_cartesian(ylim = c(0, YMAX)) + labs(title = fn, x = NULL, y = NULL) +
    theme_classic(base_size = 15) +
    theme(strip.background = element_rect(fill = "white", colour = "black"), panel.border = element_rect(colour = "black", fill = NA),
          axis.text = element_text(colour = "black", size = 13), strip.text = element_text(size = 14),
          plot.title = element_text(hjust = 0.5, size = 16))
  if (fn != "3'UTR") g <- g + theme(strip.text.y = element_blank())
  list(plot = g, stats = pw)
})
wt(bind_rows(lapply(s12, `[[`, "stats")) %>% select(region, everything()), "S25_wilcoxon.tsv")
p12 <- wrap_plots(lapply(s12, `[[`, "plot"), nrow = 1) + plot_annotation(caption = "Ribo-seq density (whole region vs window)",
       theme = theme(plot.caption = element_text(hjust = 0.5, size = 14)))
ggsave(pages[1], p12, width = 10, height = 13, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", pages[1]), p12, width = 10, height = 13, dpi = 150)

# ---------------- S27 ----------------
med <- d %>% group_by(nuclease, grp) %>%
  summarise(across(starts_with("mean_"), ~ median(.x, na.rm = TRUE)), n = n(), .groups = "drop")
wt(med, "S27_medians.tsv")
long <- bind_rows(
  med %>% transmute(nuclease, grp, region = "5'UTR", whole = mean_5UTR, w1 = mean_UTR5_last24_w1, w2 = mean_UTR5_last24_w2, w3 = mean_UTR5_last24_w3),
  med %>% transmute(nuclease, grp, region = "CDS", whole = mean_CDS, w1 = mean_CDS_first24_w1, w2 = mean_CDS_first24_w2, w3 = mean_CDS_first24_w3),
  med %>% transmute(nuclease, grp, region = "3'UTR", whole = mean_3UTR, w1 = mean_UTR3_first30_w1, w2 = NA_real_, w3 = NA_real_)) %>%
  pivot_longer(c(w1, w2, w3), names_to = "window_type", values_to = "window") %>% filter(!is.na(window))
lab14 <- c("5'UTR" = "near start\n5'UTR", "CDS" = "near start\nCDS", "3'UTR" = "near stop\n3'UTR")
sc14 <- function(r, lim) {
  x <- long %>% filter(region == r); L <- max(lim, 1.05 * max(c(x$whole, x$window), na.rm = TRUE))
  ggplot(x, aes(whole, window, colour = grp, shape = window_type)) + geom_abline(linetype = "dashed") + geom_point(size = 3) +
    facet_grid(region ~ nuclease, switch = "y", labeller = labeller(region = lab14)) +
    scale_colour_manual(values = tier_cols, labels = brk, name = NULL, limits = GL) +
    scale_shape_manual(values = c(w1 = 16, w2 = 17, w3 = 15), name = NULL, limits = c("w1", "w2", "w3")) +
    scale_x_continuous(labels = function(v) format(v, scientific = FALSE, drop0trailing = TRUE)) +
    scale_y_continuous(labels = function(v) format(v, scientific = FALSE, drop0trailing = TRUE)) +
    coord_cartesian(xlim = c(0, L), ylim = c(0, L)) + labs(x = NULL, y = NULL) +
    (if (r == "3'UTR") guides(shape = "none") else NULL) +
    theme_classic(base_size = 14) +
    theme(strip.placement = "outside", strip.background = element_rect(fill = "white", colour = "black"),
          axis.text = element_text(colour = "black", size = 13), strip.text = element_text(size = 14),
          legend.text = element_text(size = 14), legend.key.height = unit(26, "pt"))
}
schem <- ggplot() + xlim(0, 10) + ylim(0, 2.2) + theme_void(base_size = 14) +
  annotate("segment", x = 0.3, xend = 9.7, y = 0.8, yend = 0.8, linewidth = 0.7) +
  annotate("rect", xmin = 3.4, xmax = 7.0, ymin = 0.55, ymax = 1.05, fill = "grey85", colour = "black") +
  annotate("text", x = c(1.4, 5.2, 8.9), y = c(0.25, 0.8, 0.25), label = c("5'UTR", "CDS", "3'UTR"), size = 4.9) +
  annotate("text", x = c(3.4, 7.0), y = 0.25, label = c("start", "stop"), size = 4.9, fontface = "italic") +
  # windows as outlined boxes so every window boundary is visible (user request 2026-12-16, layout only);
  # dotted guides mark the start and stop codons that the windows are anchored to
  annotate("segment", x = c(3.4, 7.0), xend = c(3.4, 7.0), y = 0.55, yend = 1.6, linetype = "dotted", linewidth = 0.5) +
  annotate("rect", xmin = c(1.6, 2.2, 2.8, 3.4, 4.0, 4.6, 7.0), xmax = c(2.2, 2.8, 3.4, 4.0, 4.6, 5.2, 7.75),   # 24-nt windows = 0.6 units; 3'UTR w1 = 30 nt
           ymin = 1.22, ymax = 1.6, fill = c(rep("grey92", 6), "grey70"), colour = "black", linewidth = 0.5) +
  annotate("text", x = c(1.9, 2.5, 3.1, 3.7, 4.3, 4.9, 7.375), y = 1.41, label = c("w3", "w2", "w1", "w1", "w2", "w3", "w1"), size = 4.4)
p14 <- (schem / (sc14("5'UTR", 0.022) / (sc14("CDS", 0.022) + labs(y = "local window (median density)")) / sc14("3'UTR", 0.002) +
                  plot_layout(guides = "collect"))) +
  plot_layout(heights = c(0.11, 1)) + plot_annotation(tag_levels = list(c("A", "B")), caption = "whole region (median density)",
  theme = theme(plot.caption = element_text(hjust = 0.5, size = 14))) & theme(plot.tag = element_text(size = 18, face = "bold"))
# taller canvas (9 x 12.5 in, was 9 x 9; schematic share 0.11, was 0.16, so A keeps its size): taller scatter panels
# (user 2026-12-09, layout only); 12.5 in prints at 9.3 in for a 6.7 in width, within the A4 text area
ggsave(pages[2], p14, width = 9, height = 12.5, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", pages[2]), p14, width = 9, height = 12.5, dpi = 150)

# ---------------- S28 ----------------
dw <- d %>% filter(!is.na(mean_CDS), !is.na(mean_5UTR), !is.na(mean_3UTR))
pairs <- list(c("mean_5UTR", "mean_CDS", "5'UTR", "CDS"), c("mean_3UTR", "mean_CDS", "3'UTR", "CDS"), c("mean_3UTR", "mean_5UTR", "3'UTR", "5'UTR"))
short <- c(tier1 = "1", tier2 = "2", tier3 = "3", tier4 = "4", "ultra stop" = "US", "non SCR" = "nSCR")
s15 <- lapply(pairs, function(pp) {
  x <- dw %>% filter(.data[[pp[1]]] > 0, .data[[pp[2]]] > 0) %>% mutate(xl = log10(.data[[pp[1]]]), yl = log10(.data[[pp[2]]]))
  st <- x %>% group_by(nuclease, grp) %>%
    summarise(n = n(), slope = unname(coef(lm(yl ~ xl))[2]), r = cor(xl, yl), .groups = "drop") %>% mutate(x = pp[3], y = pp[4])
  tb <- st %>% group_by(nuclease) %>% arrange(grp) %>%
    summarise(lab = paste(c(sprintf("%-5s %5s %5s", "tier", "slope", "r"), sprintf("%-5s %5.2f %5.2f", short[as.character(grp)], slope, r)), collapse = "\n"), .groups = "drop")
  g <- ggplot(x, aes(xl, yl, group = grp)) + geom_point(colour = "grey70", alpha = 0.12, size = 0.6) +
    geom_xsidedensity(data = x[x$grp %in% c("tier1", "non SCR"), ], aes(fill = grp), alpha = 0.4, colour = "black", linewidth = 0.3) +
    geom_ysidedensity(data = x[x$grp %in% c("tier1", "non SCR"), ], aes(fill = grp), alpha = 0.4, colour = "black", linewidth = 0.3) +
    geom_smooth(aes(colour = grp), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.9) +
    geom_label(data = tb, aes(x = Inf, y = -Inf, label = lab), inherit.aes = FALSE, hjust = 1.02, vjust = -0.05, family = "mono",
               size = 3.9, label.size = 0.3, lineheight = 0.9) +
    facet_wrap(~nuclease, nrow = 1, scales = "free") +
    scale_colour_manual(values = tier_cols, labels = brk, name = NULL, limits = GL) +
    scale_fill_manual(values = c(tier1 = "#5e3c99", "non SCR" = "grey"), guide = "none") +
    labs(x = paste0("Mean Ribo-seq density (", pp[3], ", whole), log10"), y = paste0("Mean Ribo-seq density\n(", pp[4], ", whole), log10")) +
    theme_classic(base_size = 14) +
    theme(strip.background = element_rect(fill = "white", colour = "black"), panel.border = element_rect(colour = "black", fill = NA),
          axis.text = element_text(colour = "black", size = 13), ggside.panel.scale = 0.18,
          ggside.axis.text = element_blank(), ggside.axis.ticks = element_blank(), legend.text = element_text(size = 14),
          strip.text = element_text(size = 14))
  list(plot = g, stats = st)
})
wt(bind_rows(lapply(s15, `[[`, "stats")) %>% select(x, y, everything()), "S28_slopes.tsv")
p15 <- wrap_plots(lapply(s15, `[[`, "plot"), ncol = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(pages[3], p15, width = 9, height = 13, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", pages[3]), p15, width = 9, height = 13, dpi = 150)
writeLines(capture.output(sessionInfo()), file.path(out, "S25_S28_sessionInfo.txt"))
message("S25/S27/S28 written to ", out)
