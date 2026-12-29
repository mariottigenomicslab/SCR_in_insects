#!/usr/bin/env Rscript
# =============================================================================
# Step 3.3  Turn model calls into readthrough candidates and give each a score (0-15).
#
#   Candidate  a gene called by >= 1 of the 3 models (or a hit of the reporter screen), with ribosome footprints in
#              the extension and no stop-to-sense mutation. Conserved SCR genes use their own (in-sample) calls.
#   Score      number of models that call the gene (0-3) + 12 yes/no evidence components (extension length, stop
#              codon and extension conservation, stop-spanning reads, GC3, codon adaptation index, peak at the
#              second stop). A component counts 1 when the gene's value is >= the 25th percentile of the conserved
#              SCR genes called by all 3 models. This is the published score; no parameter is changed.
#
# Reads   results/3_readthrough_prediction/final_model/probabilities.tsv + config/paths.R inputs
# Writes  results/3_readthrough_prediction/candidates/
#           predictions.tsv                 per gene: role, label, call of each model
#           scored_candidates_unfiltered.tsv all candidates with score components and the published tiers (12/8/4)
#           score_thresholds.tsv            the 12 component thresholds
# Time    < 1 min.   Usage: Rscript --vanilla 3_readthrough_prediction/3_score_candidates.R
#
# Provenance: behaviour-preserving copy of fsc_score.R (mk_pr + c06_score; c06_score = copy of
#   c06_score_candidates.R sections 1-4, corrected mode) for strategy A1w.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(AnnotationDbi); library(org.Dm.eg.db) })
source("config/paths.R"); source("3_readthrough_prediction/lib_prediction.R")
P <- file.path(RESULTS, "3_readthrough_prediction")
O <- file.path(P, "candidates")
if (file.exists(file.path(O, "scored_candidates_unfiltered.tsv"))) stop("STOP: ", O, " already holds results (nothing is overwritten)")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

D <- load_inputs(); ft <- D$ft
fo <- read.delim(INPUTS$cv_folds, stringsAsFactors = FALSE)

# ---- score component tables ------------------------------------------------------------------------------------
ext <- read.delim(INPUTS$extension_lengths)
cons <- merge(read.delim(INPUTS$conservation_main), read.delim(INPUTS$conservation_second), "gene_ID", suffixes = c(".main", ".second"))
sr <- read.delim(INPUTS$stop_spanning_reads) %>% group_by(cds_id, nt_in_stop) %>%
  mutate(mean_spanning_stop_codon = mean(second_orf_reads_spanning_stop_codon),
         mean_spanning_stop_codon_in_frame = mean(second_orf_reads_spanning_stop_codon_in_frame)) %>% ungroup()
sr <- sr[!duplicated(sr$cds_id), ]; sr$transcript_id <- sub("_.*", "", sr$cds_id)
cu <- read.delim(INPUTS$codon_usage) %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
pk <- read.delim(INPUTS$second_stop_peak)
SPEC <- c(length_second_orf = "second_orf_length_score", stop_codon_identity_nt.main = "SC_main_conservation_score",
  stop_codon_identity_nt.second = "SC_second_conservation_score", mean_spanning_stop_codon = "mean_spanning_stop_codon_score",
  mean_spanning_stop_codon_in_frame = "mean_spanning_stop_codon_in_frame_score", GC3_main = "GC3_main_score",
  GC3_second = "GC3_second_score", CAI_main = "CAI_main_score", CAI_second = "CAI_second_score",
  seq_identity_nt.second = "seq_identity_nt.second_score", seq_identity_prot.second = "seq_identity_prot.second_score",
  fold_change = "fold_change_score")
NARM <- c(CAI_second = TRUE, seq_identity_prot.second = TRUE, fold_change = TRUE)
mutated <- unique(read.delim(INPUTS$stop_to_sense)$gene_ID)
scr_hits <- read.delim(INPUTS$screening_hits)
conserved_ids <- read.delim(INPUTS$conserved_scr_genes)$primary_old
gene_tab <- read.delim(INPUTS$transcript_gene, header = FALSE); colnames(gene_tab) <- c("transcript_id", "gene_ID", "length_main_orf")
FORCED_CONSERVED <- c("FBgn0032224", "FBgn0030501")   # as in the original c06 code
any_yes <- function(d) d$pred_GBM == "YES" | d$pred_LR == "YES" | d$pred_NNET == "YES"

# ---- model calls in the c05 table format ------------------------------------------------------------------------
pb <- read.delim(file.path(P, "final_model", "probabilities.tsv")); rownames(pb) <- pb$gene_ID; pb <- as.matrix(pb[, MODELS])
lab_reads <- fo$gene_ID[!fo$zero]
keep <- c(D$pred_ids, lab_reads); cl <- function(v) ifelse(v >= 0.5, "YES", "NO")
pr <- data.frame(gene_ID = keep, role = ifelse(keep %in% D$pred_ids, "prediction", "training_in_sample"),
                 label = as.character(D$X[keep, LABEL]),
                 pred_GBM = cl(pb[keep, "GBM"]), pred_LR = cl(pb[keep, "LR"]), pred_NNET = cl(pb[keep, "NNET"]))
pr$transcript_id <- ft$transcript_id[match(pr$gene_ID, ft$gene_ID)]
pr$how_many_models_predicted <- rowSums(pr[, c("pred_GBM", "pred_LR", "pred_NNET")] == "YES")

# ---- candidates and score (copy of c06 sections 1-4) ------------------------------------------------------------
pred_set <- pr[pr$role == "prediction", ]; train_set <- pr[pr$role == "training_in_sample", ]
cand <- unique(c(pred_set[any_yes(pred_set) | pred_set$gene_ID %in% scr_hits$gene_ID, ]$transcript_id,
                 train_set[any_yes(train_set) & train_set$label == "YES", ]$transcript_id))
s <- merge(data.frame(transcript_id = cand), gene_tab, "transcript_id")
s$symbol <- suppressMessages(mapIds(org.Dm.eg.db, keys = as.character(s$gene_ID), column = "SYMBOL", keytype = "FLYBASE", multiVals = "first"))
s <- merge(s, ext, "transcript_id", all = TRUE); colnames(s)[colnames(s) == "length"] <- "length_second_orf"
s <- merge(s, cons, "gene_ID"); s <- s[, colSums(!is.na(s)) > 0]
s <- merge(s, sr[, c("transcript_id", "mean_spanning_stop_codon", "mean_spanning_stop_codon_in_frame")], "transcript_id")
is_cons <- s$gene_ID %in% conserved_ids
call_of <- function(col) (s$gene_ID %in% pred_set$gene_ID[pred_set[[col]] == "YES"] & (!is_cons | s$gene_ID %in% FORCED_CONSERVED)) |
  (s$gene_ID %in% train_set$gene_ID[train_set[[col]] == "YES"] & is_cons)
s$Jungreis_predicted <- is_cons
s$gbm_predicted <- call_of("pred_GBM"); s$nnet_predicted <- call_of("pred_NNET"); s$lg_predicted <- call_of("pred_LR")
s$how_many_models_predicted <- s$gbm_predicted + s$nnet_predicted + s$lg_predicted
s <- merge(s, cu[, c("GC3_main", "GC3_second", "transcript_id")], "transcript_id", all.x = TRUE)
s <- merge(s, cu[, c("CAI_main", "CAI_second", "transcript_id")], "transcript_id", all.x = TRUE)
s <- merge(s, pk, "transcript_id", all.x = TRUE); s <- unique(s); s <- s[!duplicated(s$transcript_id), ]
ref <- s[s$Jungreis_predicted & s$how_many_models_predicted == 3, ]
thr <- sapply(names(SPEC), function(v) quantile(ref[[v]], .25, na.rm = isTRUE(NARM[v]), names = FALSE))
for (v in names(SPEC)) s[[SPEC[[v]]]] <- ifelse(s[[v]] >= thr[[v]], 1, 0)
s$final_score <- apply(s[, c("how_many_models_predicted", unname(SPEC))], 1, function(x) sum(x, na.rm = TRUE))
s <- s[order(-s$final_score), ]; s$mutation_to_sense <- s$gene_ID %in% mutated
s$tier_group <- cut(s$final_score, c(0, 3, 7, 11, 15), labels = c("tier4", "tier3", "tier2", "tier1"))
t3 <- s[s$how_many_models_predicted >= 1 & !s$mutation_to_sense, ]
t3$strategy <- "A1w"

w(pr, file.path(O, "predictions.tsv"))
w(t3, file.path(O, "scored_candidates_unfiltered.tsv"))
w(data.frame(metric = names(SPEC), threshold_q25 = unname(thr), n_reference = nrow(ref), strategy = "A1w"), file.path(O, "score_thresholds.tsv"))
log_msg("candidates: ", nrow(t3), "; published tiers 1-4: ", paste(table(t3$tier_group)[c("tier1", "tier2", "tier3", "tier4")], collapse = "/"), " -> ", O)
