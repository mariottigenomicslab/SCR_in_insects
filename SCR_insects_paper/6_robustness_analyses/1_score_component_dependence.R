#!/usr/bin/env Rscript
# =============================================================================
# Dependence among composite-score components
#
# Question: several of the 15 score components capture related evidence (3 classifiers from the
#   same Ribo-seq features; four conservation measures; total vs in-frame stop reads; GC3 vs CAI).
#   How correlated are they, and how much does the ranking depend on any one component or group?
#
# Reproduces the revision analysis (definition reconstructed and verified 2026-11-26: Spearman
#   on the BINARY 0/1 component scores of the 2,848 T3 genes; LOFO = Spearman(score, score - component)).
#
# ADDITION (proposed, not in the paper): a permutation null. Spearman(score, score - X) is high
#   by construction (approx. sqrt(14/15) ~ 0.97 for one of 15 independent items), so each observed
#   value is reported next to its expectation when components are made independent (each column
#   permuted separately, preserving its marginal frequency; 1,000 permutations, seed 20261126).
#   Observed above null means the removed information is largely redundant with other components.
#
# Provenance (release): copy of the working project's workflow/scripts/r02_score_component_sensitivity.R; the only
#   change: both arguments are required (the working-project defaults and config/paths.R are gone).
# Input  : the catalogue (step 3: results/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv)
# Outputs: <out_dir>/{component_correlation_spearman.tsv, lofo_individual.tsv, lofo_group.tsv, figure_data_S10.tsv,
#          S10_component_dependence.pdf/.png (draft drawing; the paper figure is drawn by 5_robustness_figures.R)}
# Usage  : Rscript --vanilla 6_robustness_analyses/1_score_component_dependence.R <scored_candidates_T3.tsv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(TRUE); stopifnot(length(args) == 2)   # release: both arguments required (no working-project defaults)
out <- if (length(args)) args[2] else file.path(SCR_ROOT, "results/sensitivity/R02_score_LOFO")
if (length(args) && dir.exists(out)) stop("exists, refusing to overwrite: ", out)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

s <- read.delim(if (length(args)) args[1] else file.path(PATHS$out_c06, "scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
message("input: ", if (length(args)) args[1] else "V01 default", "; candidates: ", nrow(s))
comp <- c(GBM = "gbm_predicted", LR = "lg_predicted", NNET = "nnet_predicted",
          extension_length = "second_orf_length_score",
          stop1_conservation = "SC_main_conservation_score", stop2_conservation = "SC_second_conservation_score",
          extension_nt_identity = "seq_identity_nt.second_score", extension_aa_identity = "seq_identity_prot.second_score",
          stop_reads = "mean_spanning_stop_codon_score", stop_reads_in_frame = "mean_spanning_stop_codon_in_frame_score",
          second_stop_peak = "fold_change_score",
          GC3_CDS = "GC3_main_score", GC3_extension = "GC3_second_score", CAI_CDS = "CAI_main_score", CAI_extension = "CAI_second_score")
groups <- list(`Machine learning` = c("GBM", "LR", "NNET"),
               `Ribo-seq` = c("stop_reads", "stop_reads_in_frame", "second_stop_peak"),
               Conservation = c("stop1_conservation", "stop2_conservation", "extension_nt_identity", "extension_aa_identity"),
               `Codon usage` = c("GC3_CDS", "GC3_extension", "CAI_CDS", "CAI_extension"),
               `Extension length` = "extension_length")
group_of <- setNames(rep(names(groups), lengths(groups)), unlist(groups))

B <- sapply(comp, function(cl) as.numeric(s[[cl]]))          # logical TRUE/FALSE -> 1/0; NA kept
score <- rowSums(B, na.rm = TRUE)                              # identical to final_score (NA counted as 0)
stopifnot(all(score == s$final_score))
B0 <- B; B0[is.na(B0)] <- 0

# 1. Pairwise dependence (pairwise-complete Spearman on 0/1 scores; NA = component not computable)
r <- suppressWarnings(cor(B, method = "spearman", use = "pairwise.complete.obs"))
w(data.frame(component = rownames(r), round(r, 4), check.names = FALSE), "component_correlation_spearman.tsv")

# 2. LOFO with permutation null
set.seed(20261126)
nperm <- 1000
lofo_obs <- sapply(names(comp), function(k) cor(score, score - B0[, k], method = "spearman"))
glofo_obs <- sapply(groups, function(g) cor(score, score - rowSums(B0[, g, drop = FALSE]), method = "spearman"))
null_ind <- matrix(NA, nperm, length(comp), dimnames = list(NULL, names(comp)))
null_grp <- matrix(NA, nperm, length(groups), dimnames = list(NULL, names(groups)))
for (i in seq_len(nperm)) {
  P <- apply(B0, 2, sample)                                   # independent components, same marginals
  sp <- rowSums(P)
  null_ind[i, ] <- sapply(names(comp), function(k) cor(sp, sp - P[, k], method = "spearman"))
  null_grp[i, ] <- sapply(groups, function(g) cor(sp, sp - rowSums(P[, g, drop = FALSE]), method = "spearman"))
}
summ <- function(obs, nul) data.frame(rho_observed = round(obs, 3), rho_null_median = round(apply(nul, 2, median), 3),
                                      rho_null_95 = paste0(round(apply(nul, 2, quantile, .025), 3), "-", round(apply(nul, 2, quantile, .975), 3)))
lofo <- data.frame(component = names(comp), group = group_of[names(comp)], summ(lofo_obs, null_ind))
glofo <- data.frame(group = names(groups), n_components = lengths(groups), summ(glofo_obs, null_grp))
w(lofo, "lofo_individual.tsv"); w(glofo, "lofo_group.tsv")
print(lofo, row.names = FALSE); print(glofo, row.names = FALSE)

# 3. Figure (Suppl. Fig. S10): heatmap + LOFO columns. Source data saved first.
ord <- unlist(groups)
hm <- as.data.frame(as.table(r[ord, ord])) %>% setNames(c("x", "y", "rho")) %>% mutate(panel = "Pairwise Spearman")
lc <- bind_rows(data.frame(x = "Individual LOFO", y = ord, rho = lofo_obs[ord]),
                data.frame(x = "Group LOFO", y = ord, rho = glofo_obs[group_of[ord]])) %>% mutate(panel = "Score vs. reduced score")
fd <- bind_rows(hm, lc) %>% mutate(x = factor(x, levels = c(ord, "Individual LOFO", "Group LOFO")), y = factor(y, levels = rev(ord)))
w(fd, "figure_data_S10.tsv")
p <- ggplot(fd, aes(x, y, fill = rho)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.4) +
  facet_grid(~ panel, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Spearman") +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(out, "S10_component_dependence.pdf"), p, width = 9, height = 6)
if (length(args)) { ggsave(file.path(out, "S10_component_dependence.png"), p, width = 9, height = 6, dpi = 150)
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt")) }
message("R02 done")
