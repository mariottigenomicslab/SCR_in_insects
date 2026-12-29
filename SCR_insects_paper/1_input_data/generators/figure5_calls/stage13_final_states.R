#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage13_final_states/stage13_final_states.R; changed: file paths, and left out: the draft heatmaps and printed summaries. Run by run.sh (from <out>/work).
# Stage 13 (EXPLORATORY, category 3; final exploratory Figure 5 configuration). Nothing accepted is modified.
# Four-state gene-sample classification (order matters):
#   1 canonical ORF FPKM < 10                              -> not sufficiently expressed
#   2 BG3 criteria at background tail p < 0.05 + REF spatial criteria (coverage, drop-off, first/last read position, ext FPKM >= 0.1)
#                                                          -> SCR detected (intensity: p < 0.05 / < 0.01 / < 0.001; extension > 450 nt = outside background support, no calibrated level)
#   3 no SCR detected, expected extension reads < 3 at the sampling reference rate -> insufficient sampling
#   4 no SCR detected, expected extension reads >= 3       -> SCR not detected
# Expected reads = rate x (canonical ORF FPKM + 0.01) x extension length x effective library size / 1e9; reference rates 0.070 and 0.152 (stage 12; sampling only).
# Inputs: saved stage-10 BG3 predictions (bg3_predictions_candidates.tsv.gz, clamped scores), saved BG3 model (negatives only, prediction, no refit), stage-6 tier table,
#         stage-7 effective library sizes, stored stage-6 REF k=7 clusters, V06 column order. No new model, no threshold optimisation, no BAM, no new features.
# Clustering: Ward.D2 on [expressed (0/1), SCR (detected 2 / not detected 0 / insufficient or not expressed = NA)], Euclidean with pairwise deletion (R dist): insufficient cells are missing, not absence.
# Run from the project root: R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/stage13_final_states.R
suppressPackageStartupMessages({ library(data.table); library(ComplexHeatmap); library(circlize); library(dendextend); library(grid); library(mgcv) })
OUT <- "chain/fig5_stage13_final_states"; for (d in c("tables", "figures")) dir.create(file.path(OUT, d), showWarnings = FALSE, recursive = TRUE)
wr <- function(x, f) fwrite(x, file.path(OUT, "tables", f), sep = "\t")
PTH <- 0.05; RATES <- c(r070 = 0.070, r152 = 0.152); K <- 7; thr <- c(T1 = 1, T2 = 3, T3 = Inf)
V <- "inputs"

# ---- inputs (saved) ----
p <- fread("chain/fig5_stage10_BG3_heatmaps/tables/bg3_predictions_candidates.tsv.gz")
g <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")
Ls <- fread("chain/fig5_stage7_call_confidence/ultrastop/tables/V2_effective_library_size_calibration.tsv"); Leff <- setNames(Ls$Leff, Ls$Custom.file.name)
o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds")
raw6 <- read.table(file.path(V, "figures/fig5_work_k7s4_SELML_sepnorm_annot/upstream/matirx_for_heatmap_8_and_more_version2.tsv"), check.names = FALSE)
libs <- colnames(raw6); hcc <- hclust(dist(t(as.matrix(raw6))), "ward.D2")
s6 <- fread("chain/fig5_stage6_tier_filter/tables/tier_library_SCR4_7_gene_assignments.tsv")
a9 <- readRDS("chain/s9tmp/a.rds"); cons_all <- unique(a9[pop == "conserved SCR", gene_ID]); g[, conserved := gene_ID %in% cons_all]
stopifnot(nrow(p) == nrow(g) * length(libs), all(p$Custom.file.name %in% libs), all(p$cds_id %in% g$cds_id), all(libs %in% names(Leff)))
cat_of <- setNames(as.character(o$my_sample_col$Sample_category), rownames(o$my_sample_col))[libs]; stopifnot(!anyNA(cat_of))

# ---- states ----
p[, pval := 1 - BG3_score]                                         # background tail probability P(N >= n | negative background); 1 when n = 0
p[, det := E & base3 & n_ext > 0 & pval < PTH]
p[, lvl := fifelse(!det, NA_integer_, fifelse(unsupported, 7L, fifelse(pval < 1e-3, 6L, fifelse(pval < 1e-2, 5L, 4L))))]
for (r in names(RATES)) { ex <- RATES[[r]] * (p$f_main + 0.01) * p$len_ext * Leff[p$Custom.file.name] / 1e9
  set(p, j = paste0("exp_", r), value = ex)
  set(p, j = paste0("st_", r), value = fifelse(!p$E, 1L, fifelse(p$det, p$lvl, fifelse(ex < 3, 2L, 3L)))) }
# codes: 1 not expressed; 2 insufficient sampling; 3 SCR not detected; 4 detected p<0.05; 5 p<0.01; 6 p<0.001; 7 detected, extension outside background support
SL <- c(`1` = "not sufficiently expressed", `2` = "insufficient sampling", `3` = "SCR not detected", `4` = "SCR detected, p < 0.05", `5` = "SCR detected, p < 0.01",
        `6` = "SCR detected, p < 0.001", `7` = "SCR detected, outside background support (> 450 nt)")
mat <- function(col) { x <- dcast(p, cds_id ~ Custom.file.name, value.var = col); m <- as.matrix(x[, ..libs]); rownames(m) <- x$cds_id; m[g$cds_id, ] }
M <- lapply(setNames(paste0("st_", names(RATES)), names(RATES)), mat)
nS <- rowSums(M$r070 >= 4); stopifnot(all(nS == rowSums(M$r152 >= 4)))
long <- setNames(p[, any(outL), by = cds_id][match(g$cds_id, cds_id), V1], g$cds_id)

# ---- gene sets ----
sel <- (nS >= thr[g$tier]) | g$evidence
sets <- list(`635 existing` = g$cds_id[g$included], `BG3 reselected` = g$cds_id[sel])
gg_of <- function(id) g[match(id, cds_id)]
cnt <- rbindlist(lapply(names(sets), function(s) { gg <- gg_of(sets[[s]]); x <- M$r070[sets[[s]], ]
  data.table(set = s, genes = nrow(gg), T1 = sum(gg$tier == "T1"), T2 = sum(gg$tier == "T2"), T3 = sum(gg$tier == "T3"), by_tier_rule = sum(nS[gg$cds_id] >= thr[gg$tier]),
    by_evidence_exception_only = sum(nS[gg$cds_id] < thr[gg$tier] & gg$evidence), conserved = sum(gg$conserved), conserved_pct = round(100 * mean(gg$conserved), 1),
    conserved_in_pool = sum(g$conserved), conserved_total = length(cons_all), SCR_detected_cells = sum(x >= 4), detected_outside_support = sum(x == 7),
    genes_ext_gt450 = sum(long[gg$cds_id]), genes_no_detection = sum(rowSums(x >= 4) == 0)) }))
wr(cnt, "T1_gene_counts.tsv")
wr(g[included != sel, .(cds_id, gene_ID, symbol, tier, conserved, evidence, screen, validation, nSCR_REF = nSCR, nSCR_BG3p05 = nS[cds_id], in_635 = included, in_reselected = sel[match(cds_id, g$cds_id)])][order(-in_reselected, tier)],
   "T1b_genes_gained_lost.tsv")

# ---- state distributions ----
sd_ <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(names(RATES), function(r) { x <- M[[r]][sets[[s]], ]; cons <- gg_of(sets[[s]])$conserved
  rbindlist(lapply(c("all", "conserved", "other"), function(k) { y <- if (k == "all") x else if (k == "conserved") x[cons, ] else x[!cons, ]
    tb <- table(factor(y, 1:7)); data.table(set = s, ref_rate = RATES[[r]], genes = k, state = SL[names(tb)], cells = as.integer(tb), frac = round(as.numeric(tb) / sum(tb), 3)) })) }))))
wr(sd_, "T2_state_distribution.tsv")

# ---- sampling sufficiency by library and category (expressed cells without SCR detection, and all expressed cells) ----
lib_t <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(names(RATES), function(r) { x <- M[[r]][sets[[s]], ]
  data.table(set = s, ref_rate = RATES[[r]], library = libs, category = cat_of, Leff_M = round(Leff[libs] / 1e6, 2), expressed = colSums(x >= 2), detected = colSums(x >= 4),
    insufficient = colSums(x == 2), not_detected = colSums(x == 3)) }))))
lib_t[, `:=`(insufficient_of_expressed = round(insufficient / expressed, 3), detected_of_assessable = round(detected / (detected + not_detected), 3))]
wr(lib_t, "T3_sampling_by_library.tsv")
cat_t <- lib_t[, .(libraries = .N, Leff_M_median = median(Leff_M), expressed = sum(expressed), detected = sum(detected), insufficient = sum(insufficient), not_detected = sum(not_detected)), by = .(set, ref_rate, category)]
cat_t[, `:=`(insufficient_of_expressed = round(insufficient / expressed, 3), detected_of_expressed = round(detected / expressed, 3), detected_of_assessable = round(detected / (detected + not_detected), 3))]
wr(cat_t[order(set, ref_rate, category)], "T4_sampling_by_category.tsv")

# ---- conserved and screening/validation recovery ----
grp <- list(`2-replicate hits` = g$screen == "2reps", `1-replicate hits` = g$screen == "1rep", validated = g$validation == "validated", `screen-tested non-hits` = g$screen == "0rep" & g$validation != "validated", conserved = g$conserved)
rec <- rbindlist(lapply(names(grp), function(k) { s <- grp[[k]]; data.table(group = k, in_pool = sum(s), in_635 = sum(s & g$included), REF_tier_rule = sum(s & g$pass_tier_rule),
  BG3_ge1_SCR_library = sum(s & nS >= 1), BG3_tier_rule = sum(s & nS >= thr[g$tier]), reselected_with_exception = sum(s & sel), nonconserved_in_pool = sum(s & !g$conserved),
  nonconserved_BG3_tier_rule = sum(s & !g$conserved & nS >= thr[g$tier])) }))
wr(rec, "T5_conserved_screen_validation_recovery.tsv")

# ---- negative-reference check of p < 0.05 (saved model, prediction only; same as stage 12) ----
m <- readRDS("chain/fig5_stage10_BG3_heatmaps/model_BG3_rejected_background.rds"); rF <- m$range_logF; rL <- m$range_logL
e <- copy(a9)[, `:=`(logF = pmin(pmax(logF, rF[1]), rF[2]), logL = pmin(pmax(logL, rL[1]), rL[2]))]
a9[, mu := as.numeric(predict(m$fit, e, type = "response", discrete = FALSE))]; rm(e)
a9[, pv := fifelse(n_ext > 0, pnbinom(n_ext - 1, size = m$theta, mu = mu, lower.tail = FALSE), 1)]
neg <- rbindlist(lapply(c(0.05, 0.03), function(t) { a9[, d := S & base3 & n_ext > 0 & pv < t]
  a9[pop != "screen-tested candidate", .(p_threshold = t, rows_S = sum(S), row_detection = round(sum(d) / sum(S), 4), genes = uniqueN(gene_ID)), by = pop][
    a9[pop != "screen-tested candidate", .(n = sum(d)), by = .(pop, gene_ID)][, .(ge1_lib = round(mean(n >= 1), 3), ge2_libs = round(mean(n >= 2), 3), ge3_libs = round(mean(n >= 3), 3)), by = pop], on = "pop"] }))
wr(neg, "T6_negative_reference_detection.tsv")   # rejected rows are in-sample for the full-fit model (slightly optimistic); ultrastop out-of-population

# ---- clustering: insufficient sampling = missing ----
feat <- function(x, mode) { scr <- ifelse(x >= 4, 2, ifelse(x == 3, 0, NA_real_))
  if (mode == "absence") scr[is.na(scr)] <- 0                      # sensitivity: insufficient (and not expressed) coded as absence, as in the original encoding
  cbind((x >= 2) * 1, scr) }
ari <- function(u, v) { t <- table(u, v); c2 <- function(z) sum(choose(z, 2)); e <- c2(rowSums(t)) * c2(colSums(t)) / choose(sum(t), 2); (c2(t) - e) / ((c2(rowSums(t)) + c2(colSums(t))) / 2 - e) }
perms <- function(v) if (length(v) == 1) list(v) else unlist(lapply(v, function(i) lapply(perms(setdiff(v, i)), function(q) c(i, q))), recursive = FALSE); PM <- do.call(rbind, perms(1:K))
ref_cl <- setNames(s6$cluster, g$cds_id[match(s6$gene_ID, g$gene_ID)]); ref_cl <- ref_cl[!is.na(names(ref_cl))]
clus <- list(); ariT <- list()
for (s in names(sets)) for (r in names(RATES)) for (md in c("missing", "absence")) {
  if (md == "absence" && r == "r152") next                           # absence coding does not depend on the reference rate
  x <- M[[r]][sets[[s]], ]; f <- feat(x, md); d <- dist(f); stopifnot(!anyNA(d)); hc <- hclust(d, "ward.D2")
  cl <- dendextend::cutree(hc, k = K, order_clusters_as_data = FALSE)[rownames(x)]; cl <- setNames(as.integer(cl), rownames(x))
  sh <- intersect(names(ref_cl), names(cl)); t <- table(factor(ref_cl[sh], 1:K), factor(cl[sh], 1:K)); pm <- PM[which.max(apply(PM, 1, function(q) sum(t[cbind(1:K, q)]))), ]
  map <- setNames(1:K, pm); sil <- mean(cluster::silhouette(cl, d)[, 3]); key <- paste(s, r, md, sep = " | ")
  clus[[key]] <- list(set = s, r = r, md = md, x = x, hc = hc, cl = cl, map = map, d = d)
  ariT[[key]] <- data.table(set = s, ref_rate = RATES[[r]], insufficient_coded_as = md, genes = nrow(x), shared_with_REF635 = length(sh), ARI_vs_REF_k7 = round(ari(ref_cl[sh], cl[sh]), 3), mean_silhouette = round(sil, 3)) }
ariT <- rbindlist(ariT)
for (s in names(sets)) { k1 <- clus[[paste(s, "r070", "missing", sep = " | ")]]; for (k2n in c(paste(s, "r152", "missing", sep = " | "), paste(s, "r070", "absence", sep = " | "))) {
  k2 <- clus[[k2n]]; ariT <- rbind(ariT, data.table(set = s, ref_rate = NA, insufficient_coded_as = paste("ARI:", "0.070 missing vs", sub(paste0(s, " \\| "), "", k2n)), genes = length(k1$cl), shared_with_REF635 = NA,
    ARI_vs_REF_k7 = round(ari(k1$cl, k2$cl[names(k1$cl)]), 3), mean_silhouette = NA)) } }
wr(ariT, "T7_clustering_ARI.tsv")

# ---- cluster interpretation tables (missing coding) ----
cs <- rbindlist(lapply(clus[sapply(clus, `[[`, "md") == "missing"], function(c1) { x <- c1$x; gg <- gg_of(rownames(x))
  rbindlist(lapply(1:K, function(k) { y <- x[c1$cl == k, , drop = FALSE]; gk <- gg[c1$cl == k]
    prof <- sapply(sort(unique(cat_of)), function(ct) { z <- y[, cat_of == ct, drop = FALSE]; sprintf("%.2f/%.2f", sum(z >= 4) / max(sum(z >= 3), 1), sum(z == 2) / max(sum(z >= 2), 1)) })
    data.table(set = c1$set, ref_rate = RATES[[c1$r]], cluster = k, REF_matched = c1$map[[as.character(k)]], genes = nrow(y), conserved_pct = round(100 * mean(gk$conserved)), T1_pct = round(100 * mean(gk$tier == "T1")),
      evidence = sum(gk$evidence), ext_gt450 = sum(long[rownames(y)]), median_detected_libs = as.numeric(median(rowSums(y >= 4))), zero_detection_genes = sum(rowSums(y >= 4) == 0),
      expressed = round(mean(y >= 2), 3), insufficient_of_expressed = round(sum(y == 2) / sum(y >= 2), 3), detected_of_assessable = round(sum(y >= 4) / sum(y >= 3), 3),
      top_genes = paste(head(gk$symbol[order(-rowSums(y >= 4))], 8), collapse = ","), t(prof)) })) }), fill = TRUE)
wr(cs[order(set, ref_rate, REF_matched)], "T8_cluster_summary.tsv")   # category columns: detected/assessable / insufficient/expressed
gcl <- rbindlist(lapply(clus, function(c1) data.table(set = c1$set, ref_rate = RATES[[c1$r]], insufficient_coded_as = c1$md, cds_id = names(c1$cl), cluster = c1$cl, REF_matched = c1$map[as.character(c1$cl)])))
wr(merge(gcl, g[, .(cds_id, gene_ID, symbol, tier, conserved, evidence, screen, validation)], by = "cds_id")[order(set, ref_rate, insufficient_coded_as, cluster)], "T9_gene_clusters.tsv")

