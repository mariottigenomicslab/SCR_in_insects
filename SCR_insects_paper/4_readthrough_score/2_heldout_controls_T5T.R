#!/usr/bin/env Rscript
# Control columns of Supplementary Table T15: where the held-out control genes land in the SCR score tiers.
# Each labelled gene with extension reads is scored by the models of the cross-validation fold that never saw it:
# score = number of held-out models calling SCR + score components passing the fold's own thresholds (25th percentile of
# that fold's training conserved genes called by all 3 models). Catalogue rules apply to the controls too: at least one
# model call; non-conserved genes need canonical-CDS density >= 1e-3. Counts are means over the 5 repeats.
# Ultrastop false-positive rate = controls in the tier / all ultrastop controls with CDS density >= 1e-3 (351).
# Inputs: step 3 cross-validation; the score component values of the labelled genes (1_input_data/metadata, computed in
# the authors' project). Output: results/4_readthrough_score/heldout_controls_by_tier.tsv
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("config/paths.R")
CV <- file.path(RESULTS, "3_readthrough_prediction", "cross_validation"); O <- file.path(RESULTS, "4_readthrough_score")
f_out <- file.path(O, "heldout_controls_by_tier.tsv")
if (file.exists(f_out)) stop("STOP: ", f_out, " exists (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
comp <- read.delim(file.path(TABLE_INPUTS$metadata, "labelled_gene_score_components.tsv"), check.names = FALSE)
CM <- as.matrix(comp[, -1]); rownames(CM) <- comp$gene_ID
fo <- read.delim(INPUTS$cv_folds); G <- fo$gene_ID[!fo$zero]; lab <- setNames(fo$y == "YES", fo$gene_ID); cds <- setNames(fo$cds, fo$gene_ID)
stopifnot(all(G %in% rownames(CM)))
probs <- function(f) read.delim(gzfile(file.path(CV, f))) %>% pivot_wider(names_from = model, values_from = prob) %>%
  mutate(n = (GBM >= .5) + (LR >= .5) + (NNET >= .5))
ho <- probs("heldout_probs.tsv.gz"); ins <- probs("insample_probs.tsv.gz")
passm <- function(ids, thr) { p <- sweep(CM[ids, , drop = FALSE], 2, thr, ">=") * 1; p[is.na(p)] <- 0; p }
keys <- distinct(ho, rep, fold)
long <- bind_rows(lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]; h <- semi_join(ho, k, by = c("rep", "fold")); t <- semi_join(ins, k, by = c("rep", "fold"))
  th <- apply(CM[t$gene_ID[lab[t$gene_ID] & t$n == 3], ], 2, quantile, .25, na.rm = TRUE, names = FALSE)
  data.frame(rep = k$rep, gene_ID = h$gene_ID, k = h$n, score = h$n + rowSums(passm(h$gene_ID, th))) })) %>% filter(gene_ID %in% G)
long$conserved <- lab[long$gene_ID]
long$tier <- ifelse(long$score >= 12, 1, ifelse(long$score >= 9, 2, ifelse(long$score >= 6, 3, 4)))
stopifnot(all(table(long$rep, long$gene_ID) == 1))
selected <- long %>% filter(k >= 1 & (conserved | cds[gene_ID] >= 1e-3))
nP <- sum(lab[G]); nN <- sum(!lab[G] & cds[G] >= 1e-3)
out <- selected %>% group_by(tier) %>% summarise(ultrastop = sum(!conserved) / 5, conserved = sum(conserved) / 5, .groups = "drop") %>%
  mutate(ultrastop_total = nN, conserved_total = nP, FPR = ultrastop / nN, TPR = conserved / nP, ref_FDR = ultrastop / (ultrastop + conserved))
write.table(out, f_out, sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(out), digits = 3)
