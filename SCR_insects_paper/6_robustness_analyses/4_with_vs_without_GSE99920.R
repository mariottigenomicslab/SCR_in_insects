# Robustness of SCR calls to excluding GSE99920 (Chen2017). Numbers of the figure: A Venn of predicted transcripts,
# B score difference, C score with vs without, D tier transitions, E Spearman of each ML feature, with vs without.
# The draft drawing compare_without_Chen.pdf is kept; the paper figure is drawn by 5_robustness_figures.R.
# Usage (from SCR_insects_paper/): Rscript --vanilla 6_robustness_analyses/4_with_vs_without_GSE99920.R <with T3.tsv>
#          <without T3.tsv> <with classifier_features.tsv> <without classifier_features.tsv> <out dir>
#          (feature tables from 3_with_vs_without_GSE99920_inputs.R)
# Candidate set = T3 (genes predicted by >= 1 model); "Not predicted" = score 0. Score scale and tiers come from the tables
# (score_max / tier_group columns; published 15-point tiers otherwise). Differences = without - with.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(ggvenn); library(gridExtra); library(grid) })
a <- commandArgs(TRUE); stopifnot(length(a) == 5); out <- a[5]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
TEAL <- "#287D8E"; ORANGE <- "#D95F02"; FS <- 7.5   # colours of the authors' chen2017 comparison script
TIERS <- c("Not predicted", "Tier 4", "Tier 3", "Tier 2", "Tier 1")
rd <- function(f) { d <- read.delim(f, stringsAsFactors = FALSE)
  d$tier <- if ("tier_group" %in% names(d)) sub("tier", "Tier ", d$tier_group) else
    as.character(cut(d$final_score, c(0, 3, 7, 11, 15), labels = c("Tier 4", "Tier 3", "Tier 2", "Tier 1")))
  d }
A <- rd(a[1]); B <- rd(a[2])
SMAX <- if ("score_max" %in% names(A)) A$score_max[1] else 15
u <- full_join(A[, c("transcript_id", "gene_ID", "final_score", "tier", "how_many_models_predicted")],
               B[, c("transcript_id", "final_score", "tier")], by = "transcript_id", suffix = c(".with", ".without")) %>%
  mutate(across(starts_with("final_score"), ~ coalesce(.x, 0)), across(starts_with("tier."), ~ coalesce(.x, "Not predicted")),
         diff = final_score.without - final_score.with)
w(u, "compare_scores_with_vs_without.tsv")
th <- theme_classic(base_size = FS, base_family = "Arial") + theme(axis.text = element_text(colour = "black", size = FS), axis.title = element_text(size = FS + 0.5))

# A: Venn
nw <- sum(u$final_score.with > 0 & u$final_score.without == 0); nb <- sum(u$final_score.with > 0 & u$final_score.without > 0); no <- sum(u$final_score.with == 0)
pA <- ggvenn(list(`with\nGSE99920` = u$transcript_id[u$final_score.with > 0], `without\nGSE99920` = u$transcript_id[u$final_score.without > 0]),
             fill_color = c("white", "white"), stroke_size = 0.4, set_name_size = FS / .pt * 1.0, text_size = FS / .pt * 1.25, show_percentage = FALSE) +
  coord_fixed(clip = "off")
# B: score difference (clamped at +-7, as in the original figure)
lv <- c("<= -7", as.character(-6:-1), "Exact", paste0("+", 1:6), ">= +7")
dB <- u %>% mutate(bin = factor(lv[pmin(pmax(diff, -7), 7) + 8], levels = lv)) %>% count(bin, .drop = FALSE) %>% mutate(pct = 100 * n / sum(n))
w(dB, "compare_B_score_difference.tsv")
pB <- ggplot(dB, aes(bin, pct)) + geom_col(fill = TEAL, width = 0.85) +
  geom_text(aes(label = paste0(round(pct, 1), "%")), vjust = -0.25, size = FS / .pt * 0.9) +
  scale_y_continuous(expand = expansion(c(0, 0.08))) + labs(x = "Score difference", y = "Percentage of transcripts") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# C: score with vs without (bubble size = number of transcripts; dashed identity; orange = linear fit on shared genes)
dC <- u %>% count(final_score.with, final_score.without)
w(dC, "compare_C_score_pairs.tsv")
sh <- u[u$final_score.with > 0 & u$final_score.without > 0, ]; fit <- lm(final_score.without ~ final_score.with, sh)
xl <- c("Not\npredicted", 1:SMAX)
pC <- ggplot(dC, aes(final_score.with, final_score.without)) + geom_abline(linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_count(data = u, aes(size = after_stat(n)), colour = TEAL, alpha = 0.8) +              # as in the authors' script
  geom_smooth(data = sh, method = "lm", formula = y ~ x, se = FALSE, colour = ORANGE, linewidth = 0.6) +   # fit on genes predicted in both
  scale_size_area(max_size = 3.2, breaks = c(40, 80, 120), name = "N of transcripts") +
  scale_x_continuous(breaks = 0:SMAX, labels = xl) + scale_y_continuous(breaks = 0:SMAX, labels = xl) + coord_fixed() +
  labs(x = "Final SCR score (with GSE99920)", y = "Final SCR score (without GSE99920)") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = c(0.82, 0.3), legend.title = element_text(size = FS), legend.text = element_text(size = FS - 1.5))
# D: tier transitions, % of the tier with GSE99920 (column)
dD <- u %>% count(tier.with, tier.without) %>% complete(tier.with = TIERS, tier.without = TIERS, fill = list(n = 0)) %>%
  group_by(tier.with) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(tier.with = factor(tier.with, TIERS), tier.without = factor(tier.without, TIERS),
         lab = ifelse(tier.with == "Not predicted" & tier.without == "Not predicted", "", paste0(n, "\n(", round(pct, 1), "%)")),
         pct = ifelse(lab == "", 0, pct))
w(dD, "compare_D_tier_transitions.tsv")
pD <- ggplot(dD, aes(tier.with, tier.without, fill = pct)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab), size = FS / .pt * 0.95, lineheight = 0.9) +
  scale_fill_gradient(low = "white", high = TEAL, limits = c(0, 100), name = "% of original tier") +
  scale_x_discrete(labels = c("Not\npredicted", TIERS[-1])) + scale_y_discrete(labels = c("Not\npredicted", TIERS[-1])) +
  labs(x = "SCR tier (with GSE99920)", y = "SCR tier (without GSE99920)") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top", legend.title = element_text(size = FS),
        legend.text = element_text(size = FS - 1), legend.key.height = unit(5, "pt"), legend.key.width = unit(14, "pt"), axis.line = element_blank())
# E: Spearman of each ML feature, with vs without, over T3 genes predicted by >= 2 models
fm <- read.delim(a[3], check.names = FALSE); fw <- read.delim(a[4], check.names = FALSE)
feats <- setdiff(intersect(names(fm), names(fw)), c("gene_ID", "Jungreis_detected_Ribo_detected"))
genes <- A$gene_ID[A$how_many_models_predicted >= 2]
rho <- sapply(feats, function(f) { x <- merge(fm[fm$gene_ID %in% genes, c("gene_ID", f)], fw[, c("gene_ID", f)], by = "gene_ID")
  suppressWarnings(cor(x[[2]], x[[3]], method = "spearman", use = "complete.obs")) })
nice <- function(f) { f <- sub("gini_downstream_second_second_ration", "gini_negative_ctrl_to_extension_ratio", f)
  f <- sub("gini_second_main_ration", "gini_canonical_extension_ratio", f); f <- sub("gini_drop_off_RT_rate", "gini_ratio_of_ratios", f)
  f <- sub("_main$", "_canonical_CDS", f); f <- sub("_second$", "_extension", f)
  ifelse(f %in% c("mean_coverage", "percentage_of_non_zero_bp", "gini"), paste0(f, "_neg_control"), f) }
dE <- data.frame(feature = feats, label = nice(feats), spearman = rho) %>% arrange(desc(spearman))
w(dE, "compare_E_feature_spearman.tsv")
tE <- tableGrob(data.frame(dE$label, sprintf("%.3f", dE$spearman)), rows = NULL, cols = NULL,
                theme = ttheme_minimal(base_size = FS + 2, base_family = "Arial", padding = unit(c(4, 3.2), "pt"),
                                       core = list(fg_params = list(hjust = c(rep(1, nrow(dE)), rep(0, nrow(dE))), x = c(rep(0.98, nrow(dE)), rep(0.02, nrow(dE)))))))

tag <- function(g, l) arrangeGrob(g, top = textGrob(l, x = 0.02, hjust = 0, gp = gpar(fontfamily = "Arial", fontface = 2, fontsize = 11)))
cairo_pdf(file.path(out, "compare_without_Chen.pdf"), width = 851.129 / 72, height = 698.89 / 72, family = "Arial")
grid.arrange(tag(pA, "A"), tag(pB, "B"), tag(pC, "C"), tag(pD, "D"), tag(tE, "E"), layout_matrix = rbind(c(1, 2, 2), c(3, 3, 5), c(4, 4, 5)),
             widths = c(0.75, 0.75, 1), heights = c(0.62, 1, 1))
invisible(dev.off())
s <- data.frame(with_only = nw, both = nb, without_only = sum(u$final_score.with > 0) - nb + 0 * no, n_without = sum(u$final_score.without > 0),
                pct_exact = round(100 * mean(u$diff == 0), 1), spearman_shared = round(cor(sh$final_score.with, sh$final_score.without, method = "spearman"), 3),
                tier1_retained_pct = round(100 * mean(u$tier.without[u$tier.with == "Tier 1"] == "Tier 1"), 1), feature_rho_min = round(min(rho, na.rm = TRUE), 3))
s$without_only <- sum(u$final_score.with == 0 & u$final_score.without > 0)
w(s, "compare_summary.tsv"); print(s)
