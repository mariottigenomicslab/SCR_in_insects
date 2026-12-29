###############################################################################
# SCR boosting: Rluc protein and reporter mRNA, stop vs FS, paired replicates
#
# Input: HEK_vs_S2_per_replicate.csv (written by hek_vs_s2_build.py)
#
# Each replicate is divided by the geometric mean of the sense replicates of
# the same cell line and gene (same rule for protein and mRNA):
#   Rluc ratio = rluc / gmean(rluc sense)
#   mRNA ratio = 2^(HK - Rluc + GFP) / gmean(same, sense)
#
# Boxes, pair lines and all tests use ADGF and yem only. The no-insert reporter
# (grp 1 = sense, 2 = TAA, 3 = TGA, 4 = TAG) is drawn as open diamonds only.
#
# Pairing: a stop replicate is paired with the FS replicate of the same gene,
# ATG state and replicate number
#   (ADGF TGA M+ rep1 <-> ADGF TAAA M+ rep1, ..., yem TGA M+ rep3 <-> yem TAAA M+ rep3)
#   -> 9 pairs per cell line and read-out. This assumes replicate k of the stop
#   and FS constructs were transfected and harvested together.
#
# Construct mapping (confirmed by user): M+ = ATG intact (ATG_mutated NO),
# M- = ATG mutated (YES).
#
# Layout: HEK293 (Rluc | mRNA)  S2 (Rluc | mRNA); one y axis for all four facets.
###############################################################################

library(tidyverse)
library(patchwork)

in_file <- "HEK_vs_S2_per_replicate.csv"
out_dir <- "."

stop_colors <- c(TGA = "#1b9e77", TAG = "#d95f02", TAA = "#7570b3",
                 TAAA = "#e7298a")

gmean <- function(x) exp(mean(log(x[is.finite(x) & x > 0])))

# ------------------------------------------------------------- load + map --
d <- read_csv(in_file, col_types = cols(construct = col_character())) %>%
  mutate(
    cells  = factor(cell, levels = c("HEK293", "S2")),
    symbol = recode(set, "no insert" = "NO_INSERT"),
    stop_codon = case_when(
      set == "no insert" & construct == "1" ~ "CGA",
      set == "no insert" & construct == "2" ~ "TAA",
      set == "no insert" & construct == "3" ~ "TGA",
      set == "no insert" & construct == "4" ~ "TAG",
      TRUE ~ str_extract(construct, "^[A-Z]+")),
    ATG_mutated = if_else(str_detect(construct, "M-$"), "YES", "NO"),
    sense = stop_codon %in% c("CGA", "CAG"),
    cat   = if_else(stop_codon == "TAAA", "FS", "stop"),
    mrna  = 2^(Cq_HKgeo - Cq_Rluc + Cq_GFP)
  )

rep_long <- d %>%
  group_by(cells, symbol) %>%
  mutate(Rluc = rluc / gmean(rluc[sense]),
         mRNA = mrna / gmean(mrna[sense])) %>%
  ungroup() %>%
  filter(!sense) %>%
  pivot_longer(c(Rluc, mRNA), names_to = "assay", values_to = "ratio") %>%
  filter(is.finite(ratio)) %>%
  mutate(assay = factor(assay, levels = c("Rluc", "mRNA"),
                        labels = c("Rluc protein", "mRNA (qPCR)")),
         cat   = factor(cat, levels = c("stop", "FS")),
         pair_id = paste(symbol, ATG_mutated, rep, sep = "_")) %>%
  mutate(point_type = case_when(
           symbol == "NO_INSERT" ~ "no insert (not in stats)",
           ATG_mutated == "YES"  ~ "ATG mutated",
           TRUE                  ~ "ATG intact"),
         point_type = factor(point_type, levels = c("ATG intact", "ATG mutated",
                                                    "no insert (not in stats)"))) %>%
  select(cells, assay, symbol, ATG_mutated, rep, pair_id, construct,
         stop_codon, cat, point_type, ratio)

write_csv(rep_long_all <- rep_long, file.path(out_dir, "paired_replicate_ratios.csv"))

noins    <- filter(rep_long_all, symbol == "NO_INSERT")
rep_long <- filter(rep_long_all, symbol != "NO_INSERT")   # stats + boxes

# ------------------------------------------------------------------ stats ---
pairs <- rep_long %>%
  select(cells, assay, pair_id, symbol, ATG_mutated, rep, cat, ratio) %>%
  pivot_wider(names_from = cat, values_from = ratio) %>%
  filter(!is.na(stop), !is.na(FS))

# stop vs FS, paired by replicate
t_stop_fs <- pairs %>%
  group_by(cells, assay) %>%
  summarise(
    n_pairs = n(),
    median_stop = median(stop), median_FS = median(FS),
    median_log2_FS_over_stop = median(log2(FS / stop)),
    n_FS_lower = sum(FS < stop),
    p_wilcoxon_signed_rank = wilcox.test(FS, stop, paired = TRUE,
                                         exact = TRUE)$p.value,
    p_paired_t_log2 = t.test(log2(FS), log2(stop), paired = TRUE)$p.value,
    .groups = "drop")

# Rluc vs mRNA, paired by the same replicate (same transfection)
t_luc_mrna <- rep_long %>%
  select(cells, assay, pair_id, cat, ratio) %>%
  pivot_wider(names_from = assay, values_from = ratio) %>%
  rename(Rluc = `Rluc protein`, mRNA = `mRNA (qPCR)`) %>%
  filter(!is.na(Rluc), !is.na(mRNA)) %>%
  group_by(cells, cat) %>%
  summarise(n_pairs = n(),
            median_log2_Rluc_over_mRNA = median(log2(Rluc / mRNA)),
            p_wilcoxon_signed_rank = wilcox.test(Rluc, mRNA, paired = TRUE,
                                                 exact = TRUE)$p.value,
            p_paired_t_log2 = t.test(log2(Rluc), log2(mRNA),
                                     paired = TRUE)$p.value,
            .groups = "drop")

# each group vs sense (ratio = 1)
t_vs_sense <- rep_long %>%
  group_by(cells, assay, cat) %>%
  summarise(n = n(), median_ratio = median(ratio),
            p_wilcoxon = wilcox.test(log2(ratio), mu = 0, exact = TRUE)$p.value,
            p_t_log2   = t.test(log2(ratio), mu = 0)$p.value,
            .groups = "drop")

write_csv(t_stop_fs,  file.path(out_dir, "test_stop_vs_FS_paired.csv"))
write_csv(t_luc_mrna, file.path(out_dir, "test_Rluc_vs_mRNA_paired.csv"))
write_csv(t_vs_sense, file.path(out_dir, "test_vs_sense.csv"))

# ------------------------------------------------------------------ plot ----
# Style matched to paper Fig. 3K: RNA codon names, FS in red, "AUG mut" shapes,
# "n / p" text above each pair of boxes, open boxes, grey pair lines.
# Colours sampled from the Fig. 3K image; replace with the exact hex codes from
# the paper's stop_colors if they differ.
paper_colors <- c(UAA = "#5a388d", FS = "#c22b08", UAG = "#f98015", UGA = "#2177b3")
codon_lab    <- c(TAA = "UAA", TAAA = "FS", TAG = "UAG", TGA = "UGA")

X_STOP <- 1; X_FS <- 2; X_NI <- 0.30        # no insert drawn left of the stop box
BASE   <- 13                                 # font size; paper panel ~ 3.6 x 4 in

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste0("p = ", signif(p, 2)))

prep <- function(df) df %>%
  mutate(codon = factor(codon_lab[stop_codon], levels = names(paper_colors)),
         x = if_else(cat == "FS", X_FS, X_STOP))

genes_pl <- prep(rep_long)
noins_pl <- prep(noins) %>% mutate(x = X_NI)

# Two versions are written:
#   linear scale + zoom panel for S2 Rluc  -> boxplot_Rluc_mRNA_paired_replicates.*
#   log2 scale, no zoom needed            -> boxplot_Rluc_mRNA_paired_replicates_log2.*
ZOOM_CELL <- "S2"; ZOOM_ASSAY <- "Rluc protein"

all_y <- c(genes_pl$ratio, noins_pl$ratio)

# y geometry for one panel: data range -> axis limits, label height, grey box
geom_y <- function(lo, hi, log_y) {
  if (log_y) list(lim = c(lo / 1.35, hi * 2.5), lab = hi * 1.40,
                  pad_lo = function(v) v / 1.15, pad_hi = function(v) v * 1.15)
  else       list(lim = c(0, hi * 1.30), lab = hi * 1.12,
                  pad_lo = function(v) pmax(v - 0.06 * hi, 0.003),
                  pad_hi = function(v) v + 0.06 * hi)
}

plot_cell <- function(cl, log_y = FALSE, only_assay = NULL, y_range = range(all_y),
                      zoom_frame = NULL) {
  keep <- function(df) {
    df <- filter(df, cells == cl)
    if (!is.null(only_assay)) df <- filter(df, assay == only_assay)
    df
  }
  g  <- keep(genes_pl); ni <- keep(noins_pl)
  G  <- geom_y(y_range[1], y_range[2], log_y)
  nb <- ni %>% group_by(cells, assay) %>%
    summarise(ymin = G$pad_lo(min(ratio)), ymax_r = G$pad_hi(max(ratio)), .groups = "drop")
  tx <- keep(t_stop_fs) %>%
    mutate(label = paste0("n = ", n_pairs, "\n", fmt_p(p_wilcoxon_signed_rank)))
  zb <- if (is.null(zoom_frame)) tibble(assay = factor(character(0)),
                                       ymin = numeric(0), ymax = numeric(0))
        else zoom_frame

  yscale <- if (log_y)
    scale_y_continuous(trans = "log2", limits = G$lim,
                       breaks = c(0.0625, 0.125, 0.25, 0.5, 1, 2),
                       labels = c("1/16", "1/8", "1/4", "1/2", "1", "2"),
                       expand = c(0, 0))
  else scale_y_continuous(limits = G$lim, expand = c(0.01, 0))

  ggplot(g, aes(x, ratio)) +
    geom_rect(data = nb, aes(xmin = X_NI - 0.26, xmax = X_NI + 0.26,
                             ymin = ymin, ymax = ymax_r),
              inherit.aes = FALSE, fill = "grey88", colour = NA) +
    geom_text(data = nb, aes(x = X_NI, y = ymax_r, label = "no\ninsert"),
              inherit.aes = FALSE, vjust = -0.25, size = BASE * 0.26,
              lineheight = 0.85) +
    { if (1 >= G$lim[1] && 1 <= G$lim[2])
        geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) } +
    geom_boxplot(aes(group = x), outlier.shape = NA, width = 0.6,
                 fill = NA, colour = "grey30", linewidth = 0.4) +
    geom_line(aes(group = pair_id), colour = "grey50", alpha = 0.7,
              linewidth = 0.4) +
    geom_point(aes(colour = codon, shape = ATG_mutated), size = 2.6) +
    geom_point(data = ni, aes(colour = codon, shape = ATG_mutated), size = 2.6,
               position = position_jitter(width = 0.07, height = 0, seed = 1)) +
    geom_rect(data = zb, aes(xmin = X_NI - 0.30, xmax = X_FS + 0.40,
                             ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = NA, colour = "grey40",
              linetype = "dashed", linewidth = 0.4) +
    geom_text(data = tx, aes(x = 1.5, y = G$lab, label = label),
              inherit.aes = FALSE, vjust = 0, size = BASE * 0.32,
              lineheight = 0.9) +
    facet_wrap(~assay) +
    scale_x_continuous(breaks = c(X_STOP, X_FS), labels = c("stop", "FS"),
                       limits = c(X_NI - 0.32, X_FS + 0.45), expand = c(0, 0)) +
    yscale +
    scale_colour_manual(values = paper_colors, drop = FALSE, name = NULL) +
    scale_shape_manual(values = c(NO = 16, YES = 17), name = "AUG mut") +
    theme_classic(base_size = BASE) +
    theme(strip.background = element_rect(fill = NA, colour = "black"),
          strip.text = element_text(size = BASE),
          plot.title = element_text(hjust = 0.5, size = BASE + 1),
          legend.background = element_rect(colour = "black", linewidth = 0.4)) +
    labs(title = cl, x = NULL,
         y = if (log_y) "Stop / Sense ratio (log2 scale)" else "Stop / Sense ratio")
}

# ---- version 1: linear, shared scale, plus zoom on S2 Rluc --------------------
zr <- range(c(filter(genes_pl, cells == ZOOM_CELL, assay == ZOOM_ASSAY)$ratio,
              filter(noins_pl, cells == ZOOM_CELL, assay == ZOOM_ASSAY)$ratio))
zoom_frame <- tibble(assay = factor(ZOOM_ASSAY, levels = levels(genes_pl$assay)),
                     ymin = 0.003, ymax = zr[2] * 1.10)

p_zoom <- plot_cell(ZOOM_CELL, only_assay = ZOOM_ASSAY, y_range = c(0, zr[2])) +
  labs(title = paste(ZOOM_CELL, "zoom"), y = NULL) +
  theme(panel.border = element_rect(fill = NA, colour = "grey40",
                                    linetype = "dashed", linewidth = 0.5))

p_lin <- (plot_cell("HEK293") |
          (plot_cell("S2", zoom_frame = zoom_frame) + labs(y = NULL)) |
          p_zoom) +
  plot_layout(guides = "collect", widths = c(2, 2, 1)) &
  theme(legend.position = "right")

ggsave(file.path(out_dir, "boxplot_Rluc_mRNA_paired_replicates.png"), p_lin,
       width = 11, height = 4.4, dpi = 300)
ggsave(file.path(out_dir, "boxplot_Rluc_mRNA_paired_replicates.pdf"), p_lin,
       width = 11, height = 4.4)

# ---- version 2: log2 scale, shared scale, no zoom ------------------------------
p_log <- (plot_cell("HEK293", log_y = TRUE) |
          (plot_cell("S2", log_y = TRUE) + labs(y = NULL))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(file.path(out_dir, "boxplot_Rluc_mRNA_paired_replicates_log2.png"), p_log,
       width = 9, height = 4.4, dpi = 300)
ggsave(file.path(out_dir, "boxplot_Rluc_mRNA_paired_replicates_log2.pdf"), p_log,
       width = 9, height = 4.4)
