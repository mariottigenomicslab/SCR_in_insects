#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S30 (manuscript layout): extended nucleotide context around stop codons (-15..-1 upstream,
# +4..+18 downstream), % of genes per nucleotide, tier and stop codon; consensus biases and tier gradients.
# Category: figure regeneration for any analysis version (faithful port; statistics recomputed).
#
# Port of final_paper_figures.Rmd l.3100-3739 ("nt_context_15_..._correct.pdf"; caption media-1.pdf p.17); the
# statistics are the ones of main Figure 2B (validated port in workflow/figures/fig2/fig2_panels.R) applied to 15 positions:
#   tiles    % of genes with each nucleotide (A,G,C,U from bottom) per tier (1-4, non SCR) and stop codon
#   borders  consensus bias: binomial test vs 25 % per stop, FDR < 0.05 for each of the 3 stops (BH within tier x
#            position x stop), same direction for all stops, Fisher-combined FDR < 1e-3 (BH) (notebook: borders = darkened tile
#            colour, darken 0.4)
#   boxes    tier gradient: binomial GLM n/total ~ tier number per stop x position x nucleotide, BH FDR < 1e-3, ALL
#            significant gradients boxed (main Fig 2B shows only the top 5)
#   groups   tiers from the run's T3 (15-point score 12/8/4, or the T3 tier_group when it carries score_max);
#            non SCR = every other gene of the sequence table (as in Fig 2B; includes ultrastop genes)
#   page     dots over 3rd codon positions drawn in their own row ABOVE the position strip (outside the facet); tier key
#            tiles under each column; no caption. INTERPRETIVE labels under positions ("G/C bias", "gradient (more C less A)",
#            "A bias", "mild changes", ...) are the user's manual annotations from the published page (LAB_TOP / LAB_BOT),
#            carried over and NOT re-derived; verify against S30_consensus_bias.tsv and S30_trend_glm.tsv.
#   size     notebook 25 x 4 in per row; here both rows on a 13 x 7.5 in canvas (print 6.7 in -> min 15.5 pt): text 16 pt.
# Usage: Rscript --vanilla workflow/figures/suppl/s30_stop_context_extended_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S30_<tag>.pdf/.png, S30_data.tsv, S30_trend_glm.tsv, S30_consensus_bias.tsv, S30_numbers.tsv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(stringr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S30_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) { x <- as.data.frame(x); for (cn in names(x)) if (is.character(x[[cn]]) || is.factor(x[[cn]])) x[[cn]] <- gsub("\n", " ", as.character(x[[cn]]))
  write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }
TL <- c("tier1", "tier2", "tier3", "tier4", "non\nSCR")
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
sc <- sc[sc$how_many_models_predicted != 0, ]
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
seqt <- read.delim(file.path(WP, "data/inputs/figures/table_for_r_with_all_sequences_with_more_info.tsv"))
seqt <- seqt[seqt$region %in% c("main_orf", "second_orf"), c("gene_ID", "region", "rna_seq")]
K <- 15
tn <- seqt %>% mutate(L = str_length(rna_seq), stop_codon = ifelse(region == "main_orf", substr(rna_seq, L - 2, L), NA_character_))
for (k in 1:K) {
  tn[[paste0("up", k)]] <- ifelse(tn$region == "main_orf", substr(tn$rna_seq, tn$L - 2 - k, tn$L - 2 - k), NA_character_)   # -k
  tn[[paste0("dn", k)]] <- ifelse(tn$region == "second_orf", substr(tn$rna_seq, k, k), NA_character_)                     # +3+k
}
up <- tn %>% filter(region == "main_orf") %>% select(gene_ID, stop_codon, all_of(paste0("up", 1:K)))
dn <- tn %>% filter(region == "second_orf") %>% select(gene_ID, all_of(paste0("dn", 1:K)))
tw <- merge(up, dn, "gene_ID", all = TRUE) %>% left_join(sc[, c("gene_ID", "tier_group")], by = "gene_ID") %>%
  mutate(tier_group = ifelse(is.na(tier_group), "non\nSCR", tier_group))
pos_lab <- c(setNames(as.character(-(1:K)), paste0("up", 1:K)), setNames(as.character(3 + (1:K)), paste0("dn", 1:K)))
POS <- c(as.character(-K:-1), as.character(4:(3 + K)))
pl <- tw %>% pivot_longer(c(paste0("up", 1:K), paste0("dn", 1:K)), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(pos_lab[metric], levels = POS), tier_group = factor(tier_group, levels = TL)) %>%
  filter(value %in% c("A", "C", "G", "T"), stop_codon %in% c("TAA", "TAG", "TGA"))
nums <- pl %>% filter(metric == "-1") %>% count(tier_group, stop_codon, name = "n_genes")
w(nums, "S30_numbers.tsv")
cnt <- pl %>% count(tier_group, stop_codon, metric, value) %>% complete(tier_group, stop_codon, metric, value, fill = list(n = 0)) %>%
  group_by(tier_group, stop_codon, metric) %>% mutate(total = sum(n), perc = 100 * n / total) %>% ungroup()
glm_tr <- cnt %>% mutate(tier_num = as.numeric(tier_group)) %>% group_by(stop_codon, metric, value) %>%
  group_modify(function(dat, key) {
    if (dplyr::n_distinct(dat$tier_num[dat$total > 0]) < 2) return(tibble(estimate = NA_real_, p.value = NA_real_))
    cf <- coef(summary(suppressWarnings(glm(cbind(n, total - n) ~ tier_num, data = dat, family = binomial()))))
    tibble(estimate = cf["tier_num", 1], p.value = cf["tier_num", 4]) }) %>% ungroup() %>% mutate(FDR = p.adjust(p.value, "BH"))
nt_stop <- cnt %>% mutate(delta_perc = perc - 25, p_stop = mapply(function(a, b) if (b > 0) binom.test(a, b, p = 0.25)$p.value else NA_real_, n, total)) %>%
  group_by(tier_group, metric, stop_codon) %>% mutate(FDR_stop = p.adjust(p_stop, "BH")) %>% ungroup()
cons <- nt_stop %>% group_by(tier_group, metric, value) %>% summarise(n_stops = n_distinct(stop_codon),
  consistent_direction = ifelse(all(delta_perc > 0), "enriched", ifelse(all(delta_perc < 0), "depleted", "mixed")),
  p_combined = { ps <- p_stop; ps[ps == 0] <- .Machine$double.xmin; pchisq(-2 * sum(log(ps)), df = 2 * length(ps), lower.tail = FALSE) },
  all_sig_each_stop = all(FDR_stop < 0.05), .groups = "drop") %>% mutate(FDR_combined = p.adjust(p_combined, "BH"))
# Combined FDR < 1e-3 (Fisher across the 3 stops) added 2026-12-16 so the code matches the caption; no tile changed in V06 (133/133 already passed).
sig_cons <- cons %>% filter(n_stops == 3, consistent_direction %in% c("enriched", "depleted"), all_sig_each_stop, FDR_combined < 1e-3) %>% select(tier_group, metric, value) %>% mutate(sig_consensus = TRUE)
sig_tr <- glm_tr %>% filter(FDR < 1e-3) %>% select(stop_codon, metric, value) %>% mutate(sig_trend = TRUE)
w(glm_tr, "S30_trend_glm.tsv"); w(cons, "S30_consensus_bias.tsv")
d <- cnt %>% left_join(sig_cons, by = c("tier_group", "metric", "value")) %>% left_join(sig_tr, by = c("stop_codon", "metric", "value")) %>%
  mutate(sig_consensus = sig_consensus %in% TRUE, sig_trend = sig_trend %in% TRUE,
         fill_col = scales::col_numeric(c("#4575b4", "#D9E9FA", "white", "#fee0d2", "#d73027"), domain = c(0, 50))(pmin(perc, 50)),
         border_col = colorspace::darken(fill_col, amount = 0.4),
         stop_codon = factor(gsub("T", "U", stop_codon), levels = c("UAA", "UAG", "UGA")),
         value = factor(gsub("T", "U", value), levels = c("A", "G", "C", "U")), x = as.numeric(tier_group), y = as.numeric(value))
w(d %>% select(tier_group, stop_codon, metric, value, n, total, perc, sig_consensus, sig_trend), "S30_data.tsv")
trect <- d %>% filter(sig_trend) %>% group_by(stop_codon, metric, value) %>%
  summarise(xmin = min(x) - 0.5, xmax = max(x) + 0.5, ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop")
third <- c(as.character(seq(-13, -1, 3)), as.character(seq(6, 18, 3)))
panel <- function(pos) {
  dd <- d %>% filter(metric %in% pos) %>% mutate(metric = factor(metric, levels = pos))
  tr <- trect %>% filter(metric %in% pos) %>% mutate(metric = factor(metric, levels = pos))
  strips <- setNames(pos, pos)   # position number only; the 3rd-nucleotide dot is drawn outside the strip (dotrow)
  ggplot(dd, aes(x = tier_group, y = value)) + geom_tile(aes(fill = perc), width = 0.75, height = 0.75) +
    geom_tile(data = subset(dd, sig_consensus), aes(color = border_col), fill = NA, width = 0.9, height = 0.9, linewidth = 0.4) +
    scale_color_identity() +
    geom_rect(data = tr, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "black", linewidth = 0.6, inherit.aes = FALSE) +
    scale_fill_gradientn(colours = c("#4575b4", "#D9E9FA", "white", "#fee0d2", "#d73027"), values = scales::rescale(c(0, 15, 25, 35, 50)),
                         limits = c(0, 50), breaks = c(0, 25, 50), oob = scales::squish, name = "% genes") +
    facet_grid(stop_codon ~ metric, switch = "y", labeller = labeller(metric = strips)) + labs(x = NULL, y = NULL) +
    theme_classic(base_size = 16) +
    theme(strip.placement = "outside", axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top",
          axis.text.y = element_text(size = 15.5, colour = "black"), strip.text = element_text(size = 16),
          panel.border = element_rect(color = "grey", fill = NA, linewidth = 0.5), panel.spacing = unit(0.15, "lines"),
          legend.title = element_text(size = 16), legend.text = element_text(size = 15.5))
}
# tier key strip under each row (published "SCR 1 2 3 4 n" key): drawn as a coloured x axis via a thin tile row
key <- function(pos) {
  kd <- expand.grid(tier_group = factor(TL, levels = TL), metric = factor(pos, levels = pos))
  ggplot(kd, aes(tier_group, 1, fill = tier_group)) + geom_tile(width = 0.75, height = 0.9) + facet_grid(. ~ metric) +
    scale_fill_manual(values = c("#5e3c99", "#b2abd2", "#fdb863", "#e66101", "grey80"), guide = "none") + theme_void() +
    theme(strip.text = element_blank(), panel.spacing = unit(0.15, "lines"), plot.margin = margin(0, 5.5, 0, 22))
}
# dot marking the 3rd nucleotide of each codon: its own row ABOVE the position strip (outside the facet), as on the published page
dotrow <- function(pos) {
  kd <- data.frame(metric = factor(pos, levels = pos), x = 1, y = 1, s = ifelse(pos %in% third, 2.5, 0))
  ggplot(kd, aes(x, y, size = s)) + geom_blank() + geom_point(data = kd[kd$s > 0, ], shape = 16) + scale_size_identity() +
    facet_grid(. ~ metric) + theme_void() +
    theme(strip.text = element_blank(), panel.spacing = unit(0.15, "lines"), plot.margin = margin(0, 5.5, 0, 22))
}
# interpretive labels under the columns, carried over from the published page (user annotations; NOT re-derived here;
# check them against S30_consensus_bias.tsv / S30_trend_glm.tsv). Keys = position numbers.
# The labels are the user's own annotation of changes associated with tier 1 (user decision 2026-12-16: keep the original
# labels; a relabelling derived from the all-group bias/gradient tests was rejected).
LAB_TOP <- c("-13" = "G/C bias", "-10" = "G/C bias", "-7" = "G/C bias", "-4" = "gradient\n(more C less A)", "-2" = "gradient\n(less A)")
LAB_BOT <- c("4" = "gradient\n(more C\nless A)","5" = "A bias", "7" = "mild changes", "9" = "G bias", "12" = "G/C bias",
             "15" = "G/C bias", "18" = "G/C bias")
# a label spans n columns when listed in LAB_SPAN (bracket drawn across them, as on the reference page)
LAB_SPAN <- c("7" = 3)
LAB_SHIFT <- c()   # optional horizontal nudge (column widths) per label; none needed with the original labels
labrow <- function(pos, labs) {
  ld <- data.frame(metric = factor(pos, levels = pos), x = 1, y = 1, lab = ifelse(pos %in% names(labs), labs[pos], ""),
                   span = ifelse(pos %in% names(LAB_SPAN), LAB_SPAN[pos], 1), dx = ifelse(pos %in% names(LAB_SHIFT), LAB_SHIFT[pos], 0))
  lb <- ld[ld$lab != "", ]
  ggplot(ld, aes(x, y)) +
    geom_segment(data = lb, aes(x = 1 - span / 2 + 0.08, xend = 1 + span / 2 - 0.08, y = 0.97, yend = 0.97), linewidth = 0.4) +
    geom_text(data = lb, aes(x = 1 + dx, label = lab), y = 0.85, vjust = 1, size = 5, lineheight = 0.9) +
    facet_grid(. ~ metric) + theme_void() +
    coord_cartesian(xlim = c(0.5, 1.5), ylim = c(0, 1), clip = "off") +
    theme(strip.text = element_blank(), panel.spacing = unit(0.15, "lines"), plot.margin = margin(0, 5.5, 0, 22))
}
# top band (~0.75 in) is left blank: the reference legend box (vector, copied from the user's reference PDF) is pasted
# into it afterwards by workflow/figures/suppl/paste_reference_legend.sh
P1 <- POS[1:K]; P2 <- POS[(K + 1):(2 * K)]
pg <- (plot_spacer() / dotrow(P1) / panel(P1) / key(P1) / labrow(P1, LAB_TOP) /
       dotrow(P2) / (panel(P2) + theme(legend.position = "none")) / key(P2) / labrow(P2, LAB_BOT)) +
  plot_layout(heights = c(0.27, 0.12, 1, 0.06, 0.3, 0.12, 1, 0.06, 0.3)) & theme(legend.position = "none")
# right-side row labels (reference page, media-1.pdf p.17): the figure is drawn in all but a strip at the right edge, which
# holds the two rotated labels; y = centre of each block (position strips + panels), measured on the 13 x 9.2 in page
SIDE <- 34 / 72   # strip width, inches
side <- function(lab, y) grid::textGrob(lab, x = grid::unit(1, "npc") - grid::unit(21, "pt"), y = y, rot = -90, gp = grid::gpar(fontsize = 17))
full <- grid::grobTree(
  grid::grobTree(patchwork::patchworkGrob(pg), vp = grid::viewport(x = 0, just = "left", width = grid::unit(1, "npc") - grid::unit(SIDE, "in"))),
  side("upstream of stop", 0.714), side("downstream of stop", 0.268))
ggsave(page, full, width = 13, height = 9.2, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", page), full, width = 13, height = 9.2, dpi = 150, bg = "white")
message("S30 written to ", out)
