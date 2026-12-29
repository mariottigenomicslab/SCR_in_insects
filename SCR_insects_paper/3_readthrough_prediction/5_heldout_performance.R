#!/usr/bin/env Rscript
# =============================================================================
# Step 3.5  Model performance on held-out genes (cross-validation of step 3.1), with 95 % confidence intervals.
#
#   For each model (GBM, LR, NNET) and for the combined rules (called by >= 1, >= 2 or all 3 models):
#   sensitivity, specificity, false-positive rate, balanced accuracy, accuracy, precision, AUC and PR-AUC.
#   Each gene counts once: its 5 held-out predictions (one per repeat) are averaged. The 95 % confidence interval
#   comes from resampling genes (bootstrap: 1000 draws for call-based metrics, 500 for AUC / PR-AUC; genes resampled
#   within their class, seed 20261203). Main population = the 762 labelled genes with extension reads; labelled genes
#   without extension reads are reported separately (population zero_ext; they are never candidates).
#
# Reads   results/3_readthrough_prediction/cross_validation/heldout_probs.tsv.gz, model_inputs/cv_folds.tsv
# Writes  results/3_readthrough_prediction/performance/
#           individual_models.tsv        one row per model, "estimate [95 % CI]"   (Methods/Results accuracy range)
#           individual_models_long.tsv   same, one row per metric, with confusion counts
#           combined_rules_long.tsv      >= 1 / >= 2 / all 3 models
# Time    ~1 min.   Usage: Rscript --vanilla 3_readthrough_prediction/5_heldout_performance.R
#
# Provenance: behaviour-preserving copy of workflow/scripts/fsc_evaluate.R (bootstrap machinery, eval_dec, T02/T03)
#   restricted to strategy A1w. The bootstrap draws depend only on the genes and labels, so they are identical.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
P <- file.path(RESULTS, "3_readthrough_prediction")
O <- file.path(P, "performance")
if (file.exists(file.path(O, "individual_models.tsv"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE); lab <- setNames(fo$y, fo$gene_ID); zero <- setNames(fo$zero, fo$gene_ID)
G <- fo$gene_ID; yv <- lab[G] == "YES"; reads <- !zero[G]
H <- read.delim(gzfile(file.path(P, "cross_validation", "heldout_probs.tsv.gz")), stringsAsFactors = FALSE) %>%
  pivot_wider(names_from = model, values_from = prob) %>%
  mutate(cGBM = as.numeric(GBM >= .5), cLR = as.numeric(LR >= .5), cNNET = as.numeric(NNET >= .5),
         n_models = cGBM + cLR + cNNET, mean3 = (GBM + LR + NNET) / 3, max3 = pmax(GBM, LR, NNET))
arr <- function(col) { m <- matrix(NA_real_, length(G), 5, dimnames = list(G, NULL)); m[cbind(match(H$gene_ID, G), H$rep)] <- H[[col]]; m }
Q <- sapply(c("cGBM", "cLR", "cNNET", "GBM", "LR", "NNET", "n_models", "mean3", "max3"), arr, simplify = FALSE); names(Q)[7] <- "n"
stopifnot(!anyNA(Q$GBM))

# ---- metrics and bootstrap -------------------------------------------------------------------------------------
auc <- function(truth, p) { n1 <- sum(truth); n0 <- sum(!truth); if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0) }                      # Mann-Whitney AUC
apsc <- function(truth, p) { o <- order(-p); tp <- cumsum(truth[o]); sum((tp / seq_along(o))[truth[o]]) / sum(truth) }   # PR-AUC
thr_metrics <- function(cb, idx) {
  t <- yv[idx]; c <- cb[idx]; sens <- mean(c[t]); spec <- 1 - mean(c[!t]); tp <- sum(c[t]); fp <- sum(c[!t])
  c(sensitivity = sens, specificity = spec, FPR = 1 - spec, balanced_accuracy = (sens + spec) / 2,
    accuracy = (tp + sum(1 - c[!t])) / length(t), precision = tp / (tp + fp)) }
rank_metrics <- function(Pm, idx) { t <- yv[idx]
  a <- sapply(1:5, function(r) c(auc(t, Pm[idx, r]), apsc(t, Pm[idx, r]))); c(AUC = mean(a[1, ]), PR_AUC = mean(a[2, ])) }
set.seed(20261203)
boot_idx <- function(sel, B) { ip <- which(sel & yv); ineg <- which(sel & !yv)
  t(replicate(B, c(ip[sample.int(length(ip), length(ip), TRUE)], ineg[sample.int(length(ineg), length(ineg), TRUE)]))) }
POPS <- list(reads = reads, zero_ext = !reads, all963 = rep(TRUE, length(G)))
BI <- lapply(POPS, function(p) list(thr = boot_idx(p, 1000), rk = boot_idx(p, 500)))   # same draw order as the original
ci <- function(v) quantile(v, c(.025, .975), na.rm = TRUE, names = FALSE)
eval_dec <- function(callm, Pm, pop) { sel <- POPS[[pop]]; cb <- rowMeans(callm); ii <- which(sel)
  pt <- c(thr_metrics(cb, ii), if (!is.null(Pm)) rank_metrics(Pm, ii) else c(AUC = NA, PR_AUC = NA))
  bt <- t(apply(BI[[pop]]$thr, 1, function(i) thr_metrics(cb, i)))
  br <- if (!is.null(Pm)) t(apply(BI[[pop]]$rk, 1, function(i) rank_metrics(Pm, i))) else NULL
  conf <- c(TP = sum(cb[ii][yv[ii]]), FN = sum(1 - cb[ii][yv[ii]]), FP = sum(cb[ii][!yv[ii]]), TN = sum(1 - cb[ii][!yv[ii]]))
  list(pt = pt, bt = bt, br = br, conf = conf, n_pos = sum(yv[ii]), n_neg = sum(!yv[ii])) }
DEC <- list(GBM = function(q) list(q$cGBM, q$GBM), LR = function(q) list(q$cLR, q$LR), NNET = function(q) list(q$cNNET, q$NNET),
            ge1 = function(q) list((q$n >= 1) * 1, q$max3), ge2 = function(q) list((q$n >= 2) * 1, q$mean3), all3 = function(q) list((q$n == 3) * 1, q$mean3))
EV <- list()
for (d in names(DEC)) for (pop in c("reads", "zero_ext")) {
  x <- DEC[[d]](Q); EV[[paste(d, pop, sep = "|")]] <- eval_dec(x[[1]], if (pop == "reads") x[[2]] else NULL, pop) }
tab <- bind_rows(lapply(names(EV), function(k) { e <- EV[[k]]; p <- strsplit(k, "\\|")[[1]]
  rk <- if (!is.null(e$br)) e$br else matrix(NA, 2, 2, dimnames = list(NULL, c("AUC", "PR_AUC")))
  b <- c(lapply(colnames(e$bt), function(m) e$bt[, m]), lapply(colnames(rk), function(m) rk[, m])); names(b) <- c(colnames(e$bt), colnames(rk))
  data.frame(strategy = "A1w", decision = p[1], population = p[2], n_SCR = e$n_pos, n_ultrastop = e$n_neg, metric = names(e$pt),
             estimate = round(e$pt, 4), lo = round(sapply(names(e$pt), function(m) ci(b[[m]])[1]), 4),
             hi = round(sapply(names(e$pt), function(m) ci(b[[m]])[2]), 4),
             TP = round(e$conf["TP"], 1), FN = round(e$conf["FN"], 1), FP = round(e$conf["FP"], 1), TN = round(e$conf["TN"], 1), row.names = NULL) }))
w(tab %>% filter(decision %in% MODELS), file.path(O, "individual_models_long.tsv"))
w(tab %>% filter(decision %in% c("ge1", "ge2", "all3")), file.path(O, "combined_rules_long.tsv"))
wide <- tab %>% filter(decision %in% MODELS, population == "reads") %>% mutate(v = sprintf("%.3f [%.3f, %.3f]", estimate, lo, hi)) %>%
  select(strategy, decision, population, n_SCR, n_ultrastop, metric, v) %>% pivot_wider(names_from = metric, values_from = v)
w(wide, file.path(O, "individual_models.tsv"))
acc <- tab %>% filter(decision %in% MODELS, population == "reads", metric == "accuracy")
log_msg("held-out accuracy (", acc$n_SCR[1], " SCR / ", acc$n_ultrastop[1], " ultrastop genes): ",
        paste(sprintf("%s %.1f %%", acc$decision, 100 * (acc$TP + acc$TN) / (acc$TP + acc$TN + acc$FP + acc$FN)), collapse = ", "), " -> ", O)
