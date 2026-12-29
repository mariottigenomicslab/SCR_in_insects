#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S8 (manuscript layout): SCR score tiers vs Ribo-seq support and evolutionary signatures.
# Category: figure regeneration for any analysis version (faithful port; plotting only, statistics recomputed).
#
# Port of final_paper_figures.Rmd l.14700-15216 (caption: docs/manuscript/media-1.pdf p.8):
#   groups  conserved = Jungreis_predicted TRUE; tier1-4 = the other candidates (>= 1 model);
#           ultrastop = all transcripts of the ultrastop feature table (assigned first, as in the notebook);
#           non-SCR = the remaining transcripts of the ML feature table.
#   tiers   published 15-point score: final_score >= 12 / 8 / 4 (notebook); a run whose T3 carries score_max
#           (registered revision versions, e.g. V05 12/9/6) supplies tier_group itself, as in fig1_BCDE.R.
#   A       model support 1/2/3 per group (bars labelled with n when > 10 %)
#   B-D     violins vs ultrastop with two-sided Wilcoxon stars (values above the 95th percentile trimmed per group)
#   E-H     paired violins canonical CDS vs SCR extension (stop conservation, CAI, nt identity, aa identity)
#   The notebook saved A-D (17 x 9.5 in) and E-H (16 x 9.5 in) separately; the page legend boxes ("Model support",
#   "Canonical CDS / SCR extension") and the panel letters were added in the Google-Docs/Illustrator page. Here they
#   are drawn in R so the page is complete; their wording follows the published page.
#   ULTRA_RULE (env, default v1_nonzero; user decision 2026-12-03): the ultrastop control keeps only transcripts with
#            mean_coverage_main > 0 AND mean_coverage_second > 0, as in v1 (ML script l.46-51 removed zero-coverage
#            genes before any figure). Failing ultrastop transcripts are left out (not moved to non-SCR). ULTRA_RULE=all
#            keeps every ultrastop transcript of the feature table. No effect on v1 tables (zeros already absent).
# Usage: Rscript --vanilla workflow/figures/suppl/s21_tier_gradient_page.R <run_dir> <ultrastop_features.tsv> <out_dir> <tag>
# Outputs (never overwritten: the script stops if <out_dir>/S21_<tag>.pdf exists):
#   S21_<tag>.pdf/.png page; S21_AD.pdf, S21_EH.pdf notebook-size parts; S21_*_data.tsv plotted data; S21_numbers.tsv
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 6.7 in, canvas 17 in -> minimum 20.3 pt on the canvas.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggsignif); library(ggnewscale)
  library(patchwork); library(gridExtra); library(grid)
})
args <- commandArgs(TRUE); run <- args[1]; us_file <- args[2]; out <- args[3]; tag <- args[4]
stopifnot(length(args) == 4)
page <- file.path(out, paste0("S21_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) { x <- as.data.frame(x)   # line breaks in labels ("ultra\nstop") -> space: one record per line
  for (cn in names(x)) if (is.character(x[[cn]]) || is.factor(x[[cn]])) x[[cn]] <- gsub("\n", " ", as.character(x[[cn]]))
  write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }
nums <- list(); note <- function(panel, item, value) nums[[length(nums) + 1]] <<- data.frame(panel, item, value = as.character(value))

# ---- inputs and groups ----
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
feat <- read.delim(file.path(run, "c05_ml/feature_table.tsv"), stringsAsFactors = FALSE)
us_tab <- read.delim(us_file, stringsAsFactors = FALSE); ultra_tids <- unique(us_tab$transcript_id)
if (Sys.getenv("ULTRA_RULE", "v1_nonzero") == "v1_nonzero" && "SCR_status" %in% names(us_tab))   # exclude known conserved SCR
  ultra_tids <- setdiff(ultra_tids, us_tab$transcript_id[us_tab$SCR_status == "YES"])
from_table <- "score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))
if (!from_table) sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2",
                                            sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
note("all", "tiers_from", if (from_table) "T3 tier_group" else "final_score 12/8/4")
for (t in c("tier1", "tier2", "tier3")) note("all", paste0("min_score_", t), min(sc$final_score[sc$tier_group == t]))
v5 <- sc %>% filter(how_many_models_predicted != 0) %>%
  mutate(tier_group = ifelse(as.character(Jungreis_predicted) == "TRUE", "conserved", tier_group))
GL <- c("conserved", "tier1", "tier2", "tier3", "tier4")
for (g in GL) note("all", paste0("n ", g), sum(v5$tier_group == g))

# ---- A: model support ----
models_cols <- c("0" = "white", "1" = "#DDDDDD", "2" = "#999999", "3" = "#555555")
sumtab <- v5 %>% mutate(final_score_group = factor(tier_group, levels = GL)) %>% count(final_score_group, how_many_models_predicted) %>%
  complete(final_score_group, how_many_models_predicted, fill = list(n = 0)) %>%
  group_by(final_score_group) %>% mutate(prop = n / sum(n) * 100) %>% ungroup() %>%
  mutate(how_many_models_predicted = factor(how_many_models_predicted, levels = c(0, 1, 2, 3)))
w(sumtab, "S21_A_data.tsv")
for (i in seq_len(nrow(sumtab))) note("A", paste0(sumtab$final_score_group[i], " models=", sumtab$how_many_models_predicted[i]), sumtab$n[i])
tier_cols <- c("#1D700F", "#5e3c99", "#b2abd2", "#fdb863", "#e66101", "red", "grey")
common_theme <- theme_classic(base_size = 24) + theme(axis.line = element_line(color = "black"), axis.text = element_text(color = "black", size = 21),
  panel.grid = element_blank(), legend.position = "none", plot.margin = margin(6, 8, 6, 8))
bgA <- data.frame(final_score_group = factor(GL, levels = GL))
pA <- ggplot(sumtab, aes(x = final_score_group, y = prop, fill = how_many_models_predicted)) +
  geom_rect(data = bgA, aes(xmin = as.numeric(final_score_group) - 0.5, xmax = as.numeric(final_score_group) + 0.5, ymin = -Inf, ymax = Inf),
            fill = tier_cols[1:5], alpha = 0.6, inherit.aes = FALSE) +        # tier-coloured column backgrounds of the published page
  geom_col(width = 0.75, color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(prop > 10, paste0(n), ""), color = how_many_models_predicted), position = position_stack(vjust = 0.5), size = 7.4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_fill_manual(values = models_cols, breaks = c("3", "2", "1"), name = "Model support:") +
  scale_color_manual(values = c("black", "black", "white"), guide = "none") + labs(x = NULL, y = "% of genes") +
  common_theme + theme(legend.position = "top", legend.direction = "horizontal", legend.background = element_rect(colour = "black", linewidth = 0.8),
                       legend.text = element_text(size = 22), legend.title = element_text(size = 22))

# ---- B-D: Ribo-seq violins vs ultrastop ----
df_ribo <- merge(feat, v5[, c("gene_ID", "tier_group")], "gene_ID", all = TRUE) %>%
  mutate(final_score_group = case_when(transcript_id %in% ultra_tids ~ "ultra\nstop", is.na(tier_group) ~ "non\nSCR", TRUE ~ tier_group))
df_ribo <- df_ribo[!is.na(df_ribo$transcript_id), ]
ULTRA_RULE <- Sys.getenv("ULTRA_RULE", "v1_nonzero"); stopifnot(ULTRA_RULE %in% c("v1_nonzero", "all"))
us_fail <- df_ribo$final_score_group == "ultra\nstop" & !(df_ribo$mean_coverage_main > 0 & df_ribo$mean_coverage_second > 0) %in% TRUE
note("BD", "ultrastop rule", ULTRA_RULE); note("BD", "ultrastop removed by v1 non-zero rule", if (ULTRA_RULE == "all") 0 else sum(us_fail))
if (ULTRA_RULE == "v1_nonzero") df_ribo <- df_ribo[!us_fail, ]
df_ribo$final_score_group <- factor(df_ribo$final_score_group, levels = c(GL, "ultra\nstop", "non\nSCR"))
for (lv in levels(df_ribo$final_score_group)) note("BD", paste0("n ", sub("\n", " ", lv)), sum(df_ribo$final_score_group == lv, na.rm = TRUE))
trim_outliers <- function(data, value_col, group_col = "final_score_group", lower = 0, upper = 0.95) {
  data %>% group_by(.data[[group_col]]) %>%
    mutate(q_low = quantile(.data[[value_col]], lower, na.rm = TRUE), q_high = quantile(.data[[value_col]], upper, na.rm = TRUE)) %>%
    ungroup() %>% filter(.data[[value_col]] >= q_low, .data[[value_col]] <= q_high)
}
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS")))
make_violin <- function(dat, y, ylab, panel, cap = NA) {
  ct <- theme_classic(base_size = 24) + theme(panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA), axis.text = element_text(color = "black", size = 21),
    axis.text.x = element_text(angle = 20, hjust = 0.8, vjust = 0.9))
  dtrim <- trim_outliers(dat, y); lv <- levels(dtrim$final_score_group)
  comps <- lapply(lv[lv != "ultra\nstop"], function(x) c("ultra\nstop", x))
  for (cp in comps) {
    p <- wilcox.test(dtrim[[y]][dtrim$final_score_group == cp[1]], dtrim[[y]][dtrim$final_score_group == cp[2]])$p.value
    note(panel, paste0(y, ": ultrastop vs ", sub("\n", " ", cp[2])), sprintf("%s (p=%.3g)", stars(p), p))
  }
  bp <- ggplot(dtrim, aes(x = final_score_group, y = .data[[y]], fill = final_score_group, color = final_score_group)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.8, color = "black") +
    scale_fill_manual(values = tier_cols, guide = "none") + scale_color_manual(values = tier_cols, guide = "none") + labs(x = NULL, y = ylab) + ct +
    theme(legend.position = "none")
  # brackets sit above the data, widely spaced; the axis is extended so that no label is cut off (user 2026-12-07)
  r <- range(dtrim[[y]], na.rm = TRUE); if (!is.na(cap)) { r[2] <- cap   # violin tails above cap are masked (view only)
    bp <- bp + annotate("rect", xmin = -Inf, xmax = Inf, ymin = cap, ymax = Inf, fill = "white") }
  span <- diff(r); ypos <- r[2] + span * (0.12 + 0.14 * (seq_along(comps) - 1))
  # asterisks sit high in their text box: lowered so they sit just above their own bracket without touching it
  # (vjust 0.45, user 2026-12-09; was 0.1, which left them touching the next bracket up); "NS" letters stay just above it
  ns <- sapply(comps, function(cp) wilcox.test(dtrim[[y]][dtrim$final_score_group == cp[1]], dtrim[[y]][dtrim$final_score_group == cp[2]])$p.value >= 0.05)
  for (k in list(list(i = which(!ns), vj = 0.45), list(i = which(ns), vj = -0.15))) if (length(k$i))
    bp <- bp + geom_signif(comparisons = comps[k$i], map_signif_level = stars, y_position = ypos[k$i], test = wilcox.test, tip_length = 0.008,
                           colour = "black", textsize = 7, vjust = k$vj)
  bp +
    scale_y_continuous(breaks = function(l) { b <- pretty(r); b[b >= 0] }, expand = expansion(mult = c(0.05, 0.08)))
}
pB <- make_violin(df_ribo, "gini_second_main_ration", "Gini (SCR extension) /\nGini (Canonical CDS)", "B")
pC <- make_violin(df_ribo, "percentage_of_non_zero_bp_second", "% of extension\ncovered by reads", "C")
pD <- make_violin(df_ribo, "mean_coverage_second", "ribosome density\n(extension)", "D", cap = 0.0035)
w(df_ribo[, c("transcript_id", "gene_ID", "final_score_group", "gini_second_main_ration", "percentage_of_non_zero_bp_second", "mean_coverage_second")],
  "S21_BD_data.tsv")

# ---- E-H: paired metrics ----
num_vars <- c("stop_codon_identity_nt.main", "stop_codon_identity_nt.second", "seq_identity_nt.main", "seq_identity_prot.main",
              "seq_identity_nt.second", "seq_identity_prot.second", "CAI_main", "CAI_second")
dl <- v5 %>% pivot_longer(cols = all_of(num_vars), names_to = c("metric", "orf"), names_pattern = "(.+)[\\._](main|second)$", values_to = "value") %>%
  mutate(orf = factor(ifelse(orf == "main", "Canonical", "SCR extension"), levels = c("Canonical", "SCR extension")),
         final_score_group = factor(tier_group, levels = GL))
w(dl[, c("transcript_id", "final_score_group", "metric", "orf", "value")], "S21_EH_data.tsv")
med <- dl %>% group_by(metric, orf, final_score_group) %>% summarise(n = sum(!is.na(value)), median = round(median(value, na.rm = TRUE), 3), .groups = "drop")
w(med, "S21_EH_medians.tsv")
plot_numeric_metric <- function(metric_name, ylab) {
  d <- dl %>% filter(metric == metric_name)
  bg <- d %>% distinct(final_score_group, orf) %>% mutate(x = as.numeric(final_score_group),
    xmin = ifelse(orf == levels(orf)[1], x - 0.5, x), xmax = ifelse(orf == levels(orf)[1], x, x + 0.5), ymin = -Inf, ymax = Inf, bg = orf)
  ggplot(d, aes(x = final_score_group, y = value, group = interaction(final_score_group, orf))) +
    geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = bg), inherit.aes = FALSE, alpha = 0.4, color = "black") +
    scale_fill_manual(values = c(Canonical = "grey", `SCR extension` = "grey25"), labels = c("Canonical CDS", "SCR extension"), name = NULL) +
    new_scale_fill() +
    geom_violin(aes(fill = final_score_group), position = position_dodge(width = 1), width = 1, trim = TRUE, color = "black", linewidth = 0.5) +
    geom_boxplot(aes(fill = final_score_group), position = position_dodge(width = 1), width = 0.25, outlier.size = 0.5, alpha = 0.6,
                 color = "black", linewidth = 0.4) +
    scale_fill_manual(values = tier_cols[1:5], guide = "none") + labs(x = "", y = ylab) +
    theme_classic(base_size = 24) + theme(axis.text = element_text(colour = "black", size = 21), axis.title.y = element_text(margin = margin(r = 5)),
      plot.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 24))
}
pE <- plot_numeric_metric("stop_codon_identity_nt", "Conservation of stop"); pF <- plot_numeric_metric("CAI", "CAI")
pG <- plot_numeric_metric("seq_identity_nt", "nucleotide identity"); pH <- plot_numeric_metric("seq_identity_prot", "amino acid identity")

# ---- parts at notebook sizes ----
clip <- function(p) { g <- ggplotGrob(p); g$layout$clip[g$layout$name == "panel"] <- "on"; g }
AD <- arrangeGrob(arrangeGrob(clip(pA), clip(pB), ncol = 2), arrangeGrob(clip(pC), clip(pD), ncol = 2), ncol = 1)
ggsave(file.path(out, "S21_AD.pdf"), AD, width = 17, height = 14)
EH <- (pE | pF) / (pG | pH) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out, "S21_EH.pdf"), EH, width = 16, height = 9.5)

# ---- page: A-D over E-H, panel letters as on the published page ----
lab <- function(p, l) p + labs(tag = l) + theme(plot.tag = element_text(size = 30, face = "plain"))
noleg <- function(p) p + theme(legend.position = "none")
topAD <- (lab(pA, "A") | lab(pB, "B")) / (lab(pC, "C") | lab(pD, "D"))            # A keeps its own boxed key on top
botEH <- ((lab(noleg(pE), "E") | lab(noleg(pF), "F")) / (lab(noleg(pG), "G") | lab(pH, "H"))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")      # one Canonical CDS / SCR extension key
pg <- wrap_elements(full = topAD) / wrap_elements(full = botEH) + plot_layout(heights = c(1.4, 1.05))
ggsave(page, pg, width = 17, height = 24.5)
ggsave(sub("\\.pdf$", ".png", page), pg, width = 17, height = 24.5, dpi = 150)
w(bind_rows(nums), "S21_numbers.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "S21_sessionInfo.txt"))
message("S8 written to ", out)
