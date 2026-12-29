# =============================================================================
# Shared functions for step 3 (readthrough prediction). Sourced by the numbered scripts; not run on its own.
#
# What the model is (plain language)
#   Each gene is described by 32 Ribo-seq features (for example: how many ribosome footprints lie in the coding
#   sequence, how many lie after the stop codon, how evenly they are spread = Gini index). Three machine-learning
#   models (GBM = boosted trees, LR = logistic regression, NNET = small neural network) learn to tell known
#   readthrough genes (conserved SCR, label YES) from genes that almost certainly do not read through (ultrastop
#   genes, label NO). A gene is "called" by a model when its predicted probability is >= 0.5.
#   Training uses only labelled genes WITH ribosome footprints in the readthrough extension.
#   Weights: each class gets equal total weight, and NO genes are re-weighted so that their expression (CDS
#   footprint density) distribution matches that of the YES genes (stops the model from learning expression).
#   The CDS Gini index is used as measured (not depth-adjusted).
#
# Provenance: behaviour-preserving copy of the working project's final strategy comparison, strategy A1w
#   (workflow/scripts/fsc_lib.R load_fsc + fsc_fit; v04_marco_lib.R fit_three + prob_yes = copy of c05 fit_three).
#   Only the code paths used by A1w are kept. Internal name of this analysis: V05_simplified_essential (DECISIONS S21).
# =============================================================================
suppressPackageStartupMessages({ library(caret); library(gbm); library(nnet) })
MODELS <- c("GBM", "LR", "NNET")
LABEL <- "Jungreis_detected_Ribo_detected"   # YES = conserved SCR gene, NO = ultrastop gene

w <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S "), ..., "\n", sep = "")

# ---- inputs ------------------------------------------------------------------------------------------------
# Returns the feature matrix with the RAW CDS Gini (the input matrix holds the depth-adjusted one; the two
# Gini ratios that use it are recomputed), plus per-gene CDS density, zero-extension flag and gene roles.
load_inputs <- function() {
  mm <- readRDS(INPUTS$ml_matrix)
  gs <- read.delim(INPUTS$gene_sets); ft <- read.delim(INPUTS$feature_table)
  ft <- ft[!duplicated(ft$gene_ID), ]; ft <- ft[match(rownames(mm), ft$gene_ID), ]
  stopifnot(identical(ft$gene_ID, rownames(mm)))
  mm[[LABEL]] <- factor(mm[[LABEL]], levels = c("YES", "NO"))
  stopifnot(max(abs(ft$gini_second / mm$gini_main - mm$gini_second_main_ration)) < 1e-9)   # matrix uses adjusted Gini
  X <- mm; X$gini_main <- ft$gini_main_raw
  X$gini_second_main_ration <- X$gini_second / X$gini_main
  X$gini_drop_off_RT_rate <- X$gini_downstream_second_second_ration / X$gini_second_main_ration
  stopifnot(all(is.finite(as.matrix(X[, names(X) != LABEL]))))
  list(X = X, ft = ft,
       cds = setNames(ft$mean_coverage_main, ft$gene_ID), zero = setNames(ft$zero_ext, ft$gene_ID),
       train_ids = gs$gene_ID[gs$role == "training"], pred_ids = gs$gene_ID[gs$role == "prediction"])
}

# ---- the three models (same caret calls, seeds and weights as the original c05 code) -------------------------
fit_three <- function(train, cds) {
  tab <- table(train[[LABEL]])
  wt <- ifelse(train[[LABEL]] == "YES", (1 / tab[1]) * 0.5 * 1000, (1 / tab[2]) * 0.5 * 1000)   # equal weight per class
  # expression matching of the NO genes: ratio of YES/NO shares in 10 CDS-density deciles
  d <- log10(cds[rownames(train)]); stopifnot(!anyNA(d))
  bins <- cut(d, unique(quantile(d, seq(0, 1, 0.1))), include.lowest = TRUE)
  isp <- train[[LABEL]] == "YES"
  pp <- prop.table(table(bins[isp])); pn <- prop.table(table(bins[!isp]))
  m <- ifelse(isp, 1, as.numeric(pp[as.character(bins)] / pn[as.character(bins)]))
  m[!isp & !is.finite(m)] <- 0
  m[!isp] <- m[!isp] / mean(m[!isp])
  wt <- as.numeric(wt * m)
  ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 5,
                       summaryFunction = twoClassSummary, classProbs = TRUE, savePredictions = "final")
  set.seed(1650)
  gbm_fit <- train(Jungreis_detected_Ribo_detected ~ ., data = train, method = "gbm",
                   weights = wt, verbose = FALSE, trControl = ctrl, preProcess = NULL)
  lr_fit <- train(Jungreis_detected_Ribo_detected ~ ., data = train, method = "glm",
                  trControl = ctrl, weights = wt, preProcess = c("center", "scale"))
  set.seed(1650)
  nnet_fit <- train(Jungreis_detected_Ribo_detected ~ ., data = train, method = "nnet",
                    trControl = ctrl, weights = wt, preProcess = c("center", "scale"), trace = FALSE)
  list(GBM = gbm_fit, LR = lr_fit, NNET = nnet_fit)
}
prob_yes <- function(mods, newdata) {
  p <- sapply(mods, function(m) predict(m, newdata = newdata, type = "prob")[, "YES"]); rownames(p) <- rownames(newdata); p
}

# ---- one fit: train on the labelled genes in `avail` that have extension reads; predict `newids` ----------------
# avail: data.frame(gene_ID, y, cds, zero). Returns probabilities for newids, inner-CV probabilities (caret, mean
# over repeats), in-sample probabilities of the training genes, the models and a description of the fit.
fit_model <- function(D, avail, newids) {
  X <- D$X; feats <- setdiff(names(X), LABEL)
  tr_ids <- avail$gene_ID[!avail$zero]
  tr_ids <- rownames(X)[rownames(X) %in% tr_ids]          # matrix order (drives caret's inner folds)
  tr <- X[tr_ids, c(feats, LABEL)]
  mods <- fit_three(tr, D$cds)
  inner <- do.call(cbind, lapply(names(mods), function(m) { a <- aggregate(YES ~ rowIndex, mods[[m]]$pred, mean)
    setNames(a$YES[match(seq_len(nrow(tr)), a$rowIndex)], rownames(tr)) })); colnames(inner) <- names(mods)
  list(probs = prob_yes(mods, X[newids, feats]), inner = inner, insample = prob_yes(mods, tr[, feats]),
       mods = mods, n_features = length(feats), features = feats,
       tunes = paste(sapply(names(mods), function(k) paste0(k, ":", paste(names(mods[[k]]$bestTune), unlist(mods[[k]]$bestTune),
                                                                        sep = "=", collapse = ","))), collapse = " | "),
       selected = tr_ids)
}
