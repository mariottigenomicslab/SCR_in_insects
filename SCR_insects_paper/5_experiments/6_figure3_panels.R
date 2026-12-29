#!/usr/bin/env Rscript
# RELEASE COPY of workflow/fig3_screen_luciferase/30_fig3_panels.R (working project). Change: paths are arguments
#   (stats folder, construct table, catalogue T3, label for file names, output folder); the analysis code is unchanged (behaviour-preserving refactor).
# Fig. 3D-J - step 30: plot panels from the saved panel data (steps 12, 20) and assemble one page.
# Category: bioRxiv v1 original analysis (screen + luciferase do not depend on the Ribo-seq catalogue version;
#   only the tier marks in panel I do, read from <version>/tables/c06_scoring/scored_candidates_T3.tsv).
# Usage: Rscript 6_figure3_panels.R <stats_dir> <luciferase_constructs.tsv> <catalogue T3> <label> <out_dir>
#   out_dir must not exist (nothing is overwritten). label is used in the file names (e.g. V06).
# Outputs: <out_dir>/
#   panels/Fig3{D..K}.pdf/.png, Figure3_DJ_<VERSION>.pdf/.png, panel_I_tier_marks.tsv, sessionInfo.txt
# Departures from the published look (layout only, values unchanged):
#   * panel I: no y-axis break (ggbreak not installed); rows use free y scales instead.
#   * schemes A-C are drawings and are not reproduced.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(ggrepel) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: Rscript 6_figure3_panels.R <stats_dir> <luciferase_constructs.tsv> <catalogue T3> <label> <out_dir>")
st <- args[1]; VERSION <- args[4]; fig <- args[5]
if (dir.exists(fig)) stop("output folder exists, choose a new RUN tag: ", fig)
dir.create(file.path(fig, "panels"), recursive = TRUE, showWarnings = FALSE)
rd <- function(f) read.delim(file.path(st, f), stringsAsFactors = FALSE, check.names = FALSE)

theme_set(theme_classic(base_size = 8) +
          theme(axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8),
                legend.title = element_text(size = 8), strip.text = element_text(size = 8),
                strip.background = element_blank(), plot.tag = element_text(size = 12, face = "bold")))
stop_cols <- c(UGA = "#1f77b4", UAG = "#ff7f0e", UAA = "#58388F", FS = "#BF2B0D")
to_rna <- c(TGA = "UGA", TAG = "UAG", TAA = "UAA", TAAA = "FS")
save_panel <- function(p, name, w, h) {
  ggsave(file.path(fig, "panels", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(fig, "panels", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 200)
}

# ---- D: library composition ----------------------------------------------------------------------------------
D <- rd("panelD_composition.tsv") %>%
  mutate(location_label = factor(location_label, levels = c("around stop", "CDS", "CDS & 3'UTR", "3'UTR")),
         set = factor(ifelse(set == "library", "Total library", "Selected hits"), levels = c("Selected hits", "Total library")))
pD <- ggplot(D, aes(pct, location_label, fill = set)) +
  geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = n, x = pct - 1), position = position_dodge(0.8), hjust = 1, size = 2.8,
            colour = ifelse(D$set == "Selected hits", "white", "black")) +
  scale_fill_manual(values = c("Total library" = "grey85", "Selected hits" = "grey20"), name = NULL) +
  labs(x = "% of structures", y = NULL) + theme(legend.position = "inside", legend.position.inside = c(0.75, 0.6))
save_panel(pD, "Fig3D", 60, 55)

# ---- E: controls across fractions ------------------------------------------------------------------------------
E <- rd("panelE_controls.tsv") %>%
  mutate(fraction = factor(fraction, levels = c("Ultralow", "Low", "Medium", "High", "Unsorted", "Plasmid")),
         group = factor(group, levels = c("bona-fide", "frameshift", "sense")))
grp_cols <- c("bona-fide" = "#5A6ACF", frameshift = "grey70", sense = "#6BAA5E")
pE <- ggplot(E, aes(fraction, log10cpm, fill = group)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.7, linewidth = 0.25) +
  geom_point(aes(colour = group), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 1),
             size = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = grp_cols, name = NULL) +
  scale_colour_manual(values = c("bona-fide" = "#1F2A6B", frameshift = "black", sense = "#1E5A14")) +
  labs(x = NULL, y = "log10(CPM + 1)") +
  theme(legend.position = "top", axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1))
save_panel(pE, "Fig3E", 85, 60)

# ---- F: Dark, evolutionary replicates ------------------------------------------------------------------------
Fd <- rd("panelF_dark.tsv") %>%
  mutate(fraction = factor(fraction, levels = c("Ultralow", "Low", "Medium", "High", "Unsorted", "Plasmid")))
pF <- ggplot(Fd, aes(fraction, log10cpm)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25) +
  geom_point(aes(colour = species_label), size = 1.4, position = position_jitter(width = 0.1, seed = 1)) +
  scale_colour_manual(values = c(D.ere = "grey15", D.kik = "grey75", D.mel = "#F5A742"), name = NULL) +
  labs(x = NULL, y = "log10(CPM + 1)", subtitle = "Dark (around-stop element)") +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1))
save_panel(pF, "Fig3F", 55, 60)

# ---- G: replicate agreement --------------------------------------------------------------------------------
G <- rd("panelG_replicates.tsv") %>% mutate(n_sig = factor(n_sig, levels = c("0rep", "1rep", "2rep")))
sig_cols <- c("0rep" = "grey80", "1rep" = "grey35", "2rep" = "#3C8CE7")
lab <- G %>% filter(!is.na(label))
lim <- c(-1, 1) * ceiling(max(abs(c(G$x, G$y))))
g_main <- ggplot(G, aes(x, y, colour = n_sig)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_point(data = arrange(G, n_sig), size = 0.7) +
  geom_label_repel(data = lab, aes(label = symbol_plot), size = 2.4, label.size = 0.2, label.padding = 0.1,
                   colour = ifelse(lab$label == "validated", "#2F7BD6", "grey50"), segment.colour = "grey30",
                   segment.size = 0.25, min.segment.length = 0, box.padding = 0.35, force = 3, force_pull = 0.5,
                   xlim = lim, ylim = lim, max.overlaps = Inf, max.time = 3, seed = 1) +
  scale_colour_manual(values = sig_cols, name = "Significant", labels = c("0 reps", "1 rep", "2 reps")) +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(x = "signed log10 (FDR) rep1", y = "signed log10 (FDR) rep2") +
  guides(colour = guide_legend(override.aes = list(size = 1.6))) +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification = c(0, 1),
        legend.background = element_rect(colour = "black", linewidth = 0.2), legend.key.size = unit(3, "mm"),
        legend.margin = margin(1, 2, 1, 2))
g_top <- ggplot(G, aes(x, fill = n_sig)) + geom_density(alpha = 0.6, linewidth = 0.2) +
  scale_x_continuous(limits = lim) + scale_fill_manual(values = sig_cols, guide = "none") + theme_void()
g_right <- ggplot(G, aes(y, fill = n_sig)) + geom_density(alpha = 0.6, linewidth = 0.2) + coord_flip() +
  scale_x_continuous(limits = lim) + scale_fill_manual(values = sig_cols, guide = "none") + theme_void()
pG <- g_top + plot_spacer() + g_main + g_right + plot_layout(ncol = 2, widths = c(6, 1), heights = c(1, 6))
save_panel(pG, "Fig3G", 90, 90)

# ---- H: basal SCR ------------------------------------------------------------------------------------------
cell_lv <- c("S2", "24B5-B8", "BG3", "HEK293", "C2C12")
cell_cols <- c(S2 = "grey85", "24B5-B8" = "grey55", BG3 = "grey35", HEK293 = "#6BAA5E", C2C12 = "white")
Hm <- rd("panelH_basal.tsv") %>% mutate(stop = factor(to_rna[stop_codon], levels = c("UGA", "UAG", "UAA")),
                                        cells = factor(cells, levels = cell_lv))
Hp <- rd("panelH_basal_points.tsv") %>% mutate(stop = factor(to_rna[stop_codon], levels = c("UGA", "UAG", "UAA")),
                                               cells = factor(cells, levels = cell_lv))
pd <- position_dodge(0.85)
pH <- ggplot(Hm, aes(stop, mean, fill = cells)) +
  geom_col(position = pd, width = 0.8, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), position = pd, width = 0.25, linewidth = 0.3) +
  geom_point(data = Hp, aes(y = new_RT_rate, group = cells), position = pd, size = 0.6, show.legend = FALSE) +
  scale_fill_manual(values = cell_cols, name = "Cells") + labs(x = NULL, y = "SCR rate (%)")
save_panel(pH, "Fig3H", 75, 55)

# ---- I: luciferase validation ------------------------------------------------------------------------------
cfg <- read.delim(args[2], stringsAsFactors = FALSE)
t3f <- args[3]
if (!file.exists(t3f)) stop("catalogue not found: ", t3f)   # release guard: no silent all-NA tier marks (bug fix 2026-12-04)
if (file.exists(t3f)) {
  t3 <- read.delim(t3f, stringsAsFactors = FALSE)[, c("symbol", "tier_group")] %>%
    mutate(symbol_key = toupper(symbol), tier_version = sub("tier", "", tier_group))
  cfg <- cfg %>% left_join(t3 %>% dplyr::select(symbol_key, tier_version), by = "symbol_key")
} else cfg$tier_version <- NA
cfg <- cfg %>% mutate(tier_shown = coalesce(tier_version, paste0(tier_published, "†")),   # dagger = no tier in VERSION
                      mark = paste0(c(around_stop = "*", CDS_UTR = "#", UTR = "&")[insert_type], tier_shown))
write.table(cfg, file.path(fig, "panel_I_tier_marks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

I <- rd("panelI_values.tsv") %>% left_join(cfg %>% dplyr::select(symbol_key, display, mark), by = "symbol_key") %>%
  mutate(display = factor(display, levels = cfg$display), cells = factor(cells, levels = c("S2", "HEK293", "C2C12")),
         cond = factor(c("stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut")[order_group],
                       levels = c("stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut")))
Is <- I %>% group_by(cells, display, symbol_key, cond, stop_codon, ATG_mutated) %>%
  summarise(mean = mean(new_RT_rate), se = sd(new_RT_rate) / sqrt(n()), n = n(), nr = all(ND), ymax = max(new_RT_rate),
            .groups = "drop")
tt <- rd("panelI_ttests.tsv") %>% filter(p < 0.05) %>%
  left_join(cfg %>% dplyr::select(symbol_key, display), by = "symbol_key") %>%
  mutate(display = factor(display, levels = cfg$display), cells = factor(cells, levels = levels(I$cells)),
         x1 = match(group1, levels(I$cond)), x2 = match(group2, levels(I$cond)))
top <- Is %>% group_by(cells, display) %>% summarise(top = max(mean + coalesce(se, 0), ymax), .groups = "drop")
rowmax <- top %>% group_by(cells) %>% summarise(rm = max(top))
tt <- tt %>% left_join(top, by = c("cells", "display")) %>% left_join(rowmax, by = "cells") %>%
  group_by(cells, display) %>% mutate(k = row_number(), yb = top + rm * 0.09 * k) %>% ungroup()
# bars are packed per gene (positions = conditions present for that gene in any cell line), as in the figure
pos <- I %>% distinct(display, cond) %>% arrange(display, cond) %>% group_by(display) %>%
  mutate(xi = row_number()) %>% ungroup()
Is <- Is %>% left_join(pos, by = c("display", "cond"))
xlims <- pos %>% group_by(display) %>% summarise(lo = 0.4, hi = max(xi) + 0.6) %>%      # identical x range in bars + strip
  pivot_longer(c(lo, hi), values_to = "xi")
I  <- I %>% left_join(pos, by = c("display", "cond"))
tt <- tt %>% mutate(g1 = factor(group1, levels = levels(I$cond)), g2 = factor(group2, levels = levels(I$cond))) %>%
  left_join(pos %>% rename(g1 = cond, x1p = xi), by = c("display", "g1")) %>%
  left_join(pos %>% rename(g2 = cond, x2p = xi), by = c("display", "g2"))
not_conf <- c("Lcp65Ag2", "Reb", "CG31140")                     # grey box "SCR not confirmed" in the figure
shade <- tibble(display = factor(not_conf, levels = cfg$display), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
strip_lab <- setNames(paste0(cfg$display, "\n", cfg$mark), cfg$display)
pI_main <- ggplot(Is, aes(xi, mean)) +
  geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = "grey93") +
  geom_hline(yintercept = 10, linetype = 2, linewidth = 0.3) +
  geom_col(width = 0.85, fill = "grey88", colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3, linewidth = 0.3) +
  geom_point(data = I, aes(xi, new_RT_rate), size = 0.5, position = position_jitter(width = 0.12, seed = 1)) +
  geom_text(data = filter(Is, nr), aes(y = ymax, label = "NR"), vjust = -0.6, size = 2.2, fontface = "bold") +
  geom_segment(data = tt, aes(x = x1p, xend = x2p, y = yb, yend = yb), linewidth = 0.25) +
  geom_text(data = tt, aes(x = (x1p + x2p) / 2, y = yb, label = p.signif), vjust = 0.15, size = 2.2) +
  geom_blank(data = tidyr::crossing(xlims, cells = factor(levels(I$cells), levels = levels(I$cells))),
             aes(x = xi), inherit.aes = FALSE) +
  facet_grid(cells ~ display, scales = "free", space = "free_x", switch = "y",
             labeller = labeller(display = strip_lab)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "SCR rate (% of sense)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.placement = "outside",
        panel.spacing.x = unit(1.2, "mm"), strip.text.x = element_text(size = 7, angle = 35, hjust = 0.2, vjust = 0), strip.clip = "off")
# annotation strip under the bars (published: AUG mut / Frameshift / Stop codon diamonds)
ann <- I %>% distinct(display, xi, stop_codon, ATG_mutated) %>%
  mutate(`AUG mut` = ATG_mutated == "YES", Frameshift = stop_codon == "TAAA",
         stop = ifelse(stop_codon == "TAAA", NA, to_rna[stop_codon])) %>%
  pivot_longer(c(`AUG mut`, Frameshift), names_to = "row", values_to = "on") %>%
  bind_rows(distinct(., display, xi, stop) %>% mutate(row = "Stop codon", on = !is.na(stop))) %>%
  filter(on) %>% mutate(row = factor(row, levels = c("Stop codon", "Frameshift", "AUG mut")),
                        fill = ifelse(row == "Stop codon", stop, "none"), strip_row = "C2C12")   # invisible strip text
pI_ann <- ggplot(ann, aes(xi, row)) +
  geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey93") +
  geom_point(aes(colour = fill), shape = 18, size = 2, show.legend = FALSE) +
  scale_colour_manual(values = c(stop_cols, none = "grey20")) +
  geom_blank(data = xlims %>% mutate(strip_row = "C2C12"), aes(x = xi), inherit.aes = FALSE) +
  facet_grid(strip_row ~ display, scales = "free_x", space = "free_x", switch = "y") +   # same gtable layout as pI_main
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL,
       caption = paste0("* no structure, region around stop;  # RNAz structure in CDS & 3'UTR;  & RNAz structure in 3'UTR;",
                        "  digit = tier in ", VERSION, "\n(\u2020 = no tier in this version; published value).",
                        "  Shaded: SCR not confirmed.  NR: non-reliable (Rluc < 90,000).")) +
  theme(strip.text.x = element_blank(), strip.text.y.left = element_text(colour = NA), strip.placement = "outside",
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), axis.text.y = element_text(size = 7), panel.spacing.x = unit(1.2, "mm"),
        plot.caption = element_text(size = 6, hjust = 0))
pI <- pI_main / pI_ann + plot_layout(heights = c(12, 2.2))
save_panel(pI, "Fig3I", 180, 125)

# ---- J: S2 vs HEK293 ------------------------------------------------------------------------------------------
J  <- rd("panelJ_means.tsv") %>% mutate(stop = factor(to_rna[stop_codon], levels = names(stop_cols)),
                                        label = cfg$display[match(symbol_key, cfg$symbol_key)])
Jc <- rd("panelJ_correlation.tsv")
fitJ <- lm(mean_rt_HEK293 ~ mean_rt_S2, data = filter(J, !excluded_in_code))
pJ <- ggplot(J, aes(mean_rt_S2, mean_rt_HEK293, colour = stop, shape = ATG_mutated)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, linewidth = 0.5) +
  geom_abline(slope = coef(fitJ)[2], intercept = coef(fitJ)[1], linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_rt_HEK293 - se_rt_HEK293, ymax = mean_rt_HEK293 + se_rt_HEK293), width = 0, linewidth = 0.3) +
  geom_errorbar(aes(xmin = mean_rt_S2 - se_rt_S2, xmax = mean_rt_S2 + se_rt_S2), width = 0, linewidth = 0.3, orientation = "y") +
  geom_point(size = 1.8) +
  geom_text_repel(data = filter(J, mean_rt_S2 > 3 | mean_rt_HEK293 > 1.5), aes(label = label), size = 2.6,
                  show.legend = FALSE, seed = 1) +
  scale_colour_manual(values = stop_cols, name = NULL) + scale_shape_manual(values = c(NO = 16, YES = 17), name = "AUG mut") +
  labs(x = "SCR rate in S2 (%)", y = "SCR rate in HEK293 (%)",
       subtitle = sprintf("all: R = %.2f, p = %.2g\nexcl. CG6282 + Dark FS: R = %.2f, p = %.2g",
                          Jc$r[1], Jc$p[1], Jc$r[2], Jc$p[2])) +
  theme(plot.subtitle = element_text(size = 7))
save_panel(pJ, "Fig3J", 80, 65)

# ---- Assemble D-J -------------------------------------------------------------------------------------------
wrapG <- wrap_elements(full = pG)
page <- (pD | pE | pF) / (wrapG + pH + plot_layout(widths = c(1.35, 1))) / wrap_elements(full = pI) / (pJ | plot_spacer()) +
  plot_layout(heights = c(1, 1.1, 2.4, 1)) + plot_annotation(tag_levels = list(c("D", "E", "F", "G", "H", "I", "J")))
stem <- file.path(fig, paste0("Figure3_DJ_", VERSION))
ggsave(paste0(stem, ".pdf"), page, width = 190, height = 297, units = "mm", device = cairo_pdf)
ggsave(paste0(stem, ".png"), page, width = 190, height = 297, units = "mm", dpi = 150)
writeLines(capture.output(sessionInfo()), file.path(fig, "sessionInfo.txt"))
cat("written:", stem, ".pdf/.png and", length(list.files(file.path(fig, "panels"))), "panel files\n")
