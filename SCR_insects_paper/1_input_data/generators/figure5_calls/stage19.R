#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage19_background_reliability/stage19.R; changed: file paths, and left out: the line that only printed tables/c06_scoring/tier_fdr_reference.tsv. Run by run.sh (from <out>/work).
# Stage 19 (EXPLORATORY, category 3): reliability of SCR detections in the eight Figure 5 clusters (stage 18b, k = 2 + 6).
# Saved calls, saved GAM thresholds, saved BG3 model (prediction only). No BAM, no refit, no reclustering.
# Run from the project root: R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/stage19.R
suppressPackageStartupMessages({ library(data.table); library(mgcv); library(splines); library(Matrix) })
set.seed(19); OUT <- "chain/fig5_stage19_background_reliability"; wr <- function(x, f) fwrite(x, file.path(OUT, "tables", f), sep = "\t")
S15 <- "chain/fig5_stage15_length_GAM_uniform_filter/tables"; S18 <- "two_block/tables"; V <- "inputs"
NB <- 2000; NBL <- 1000; MINN <- 30; CL <- paste0("C", 1:8)
CATS <- c("early_embryo", "late_embryo", "heads", "bodies", "ovaries", "oocyte", "S2_cells")
sm <- fread(file.path(S15, "sample_metadata.tsv")); libs <- sm$library; cat_of <- sm$category
gm <- fread(file.path(S15, "gene_metadata.tsv")); G <- fread(file.path(S18, "k2k6_gene_clusters.tsv")); stopifnot(!anyDuplicated(G$gene_ID))
G <- merge(G, gm[, .(gene_ID, tier, conserved, validated, screen)], by = "gene_ID")
# ---- candidate cells ----
L <- fread(file.path(S15, "long_gene_library.tsv.gz"))[gene_ID %in% G$gene_ID]
L <- L[, .(gene_ID, library, f = canonical_FPKM, len = ext_length, E = expressed, ex = expected_reads, det = state_new >= 4, state = state_new)]
L[, cluster := G$cluster[match(gene_ID, G$gene_ID)]]
# ---- negative-reference calls with the final (Stage 15) criteria ----
load(file.path(S15, "gam_functions.RData")); source("scripts/hybrid_thresholds.R")
a <- readRDS("chain/s9tmp/a.rds")[pop %in% c("ultrastop pseudo-extension", "classifier-rejected")]; a[, length := len_ext]
Ls <- fread("chain/fig5_stage7_call_confidence/ultrastop/tables/V2_effective_library_size_calibration.tsv")
ad <- thr_hybrid(a)
pos <- with(a, expression >= 0.1 & first_quartile_of_the_length >= as.numeric(index_of_first_nonzero) & as.numeric(index_of_last_nonzero) >= last_quartile_of_the_length); pos[is.na(pos)] <- FALSE
sp <- pos & a$percentage_of_non_zero_bp >= ad$cov & a$drop_off <= ad$drop; sp[is.na(sp)] <- FALSE
m <- readRDS("chain/fig5_stage10_BG3_heatmaps/model_BG3_rejected_background.rds")
e <- copy(a)[, `:=`(logF = pmin(pmax(logF, m$range_logF[1]), m$range_logF[2]), logL = pmin(pmax(logL, m$range_logL[1]), m$range_logL[2]))]
mu <- as.numeric(predict(m$fit, e, type = "response", discrete = FALSE))
pv <- fifelse(a$n_ext > 0, pnbinom(a$n_ext - 1, size = m$theta, mu = mu, lower.tail = FALSE), 1)
a[, `:=`(det = S & sp & n_ext > 0 & pv < 0.05, ex = 0.070 * (f_main + 0.01) * len_ext * Ls$Leff[match(Custom.file.name, Ls$Custom.file.name)] / 1e9)]
N <- a[, .(gene_ID, pop = fifelse(pop == "classifier-rejected", "rejected", "ultrastop"), library = Custom.file.name, f = f_main, len = len_ext, E = S, ex, det)]
rm(a, e); stopifnot(all(N$library %in% libs), !anyNA(N$det))
# reproduction check against stage 15 T5 (>= 2 samples, gam = new)
ref <- fread(file.path(S15, "T5_negative_reference_detection.tsv"))[gam == "new"]
k <- N[, .(k = sum(det)), by = .(pop, gene_ID)]; rep_ <- k[, .(ge2 = round(mean(k >= 2), 4)), by = pop]
stopifnot(all(abs(rep_$ge2 - ref$ge2[match(rep_$pop, ref$pop)]) < 5e-4)); print(rep_)
# ---- matching keys ----
fb <- function(v) cut(v, c(-Inf, 30, 100, 300, Inf), c("10-30", "30-100", "100-300", ">300"))
lb <- function(v) cut(v, c(0, 30, 60, 150, 450, Inf), c("<=30", "31-60", "61-150", "151-450", ">450"))
for (d in list(L, N)) { d[, cat := cat_of[match(library, libs)]]; d[, `:=`(k1 = paste(library, fb(f), lb(len)), k2 = paste(cat, fb(f), lb(len)), k3 = paste(fb(f), lb(len)))] }
cells <- L[E == TRUE]
# ---- B: matched pass rates, expected background calls, bootstrap over cluster genes and reference genes ----
run <- function(P, assess) {
  r <- N[pop == P & E == TRUE]; x <- copy(cells)
  if (assess) { r <- r[ex >= 3]; x <- x[ex >= 3] }
  genes <- unique(r$gene_ID); gi <- match(r$gene_ID, genes)
  mats <- lapply(c("k1", "k2", "k3"), function(kk) { keys <- unique(r[[kk]]); i <- match(r[[kk]], keys)
    list(keys = keys, n = sparseMatrix(i, gi, x = 1, dims = c(length(keys), length(genes))), d = sparseMatrix(i, gi, x = as.numeric(r$det), dims = c(length(keys), length(genes)))) })
  idx <- sapply(1:3, function(l) match(x[[paste0("k", l)]], mats[[l]]$keys))
  nn <- sapply(1:3, function(l) { v <- Matrix::rowSums(mats[[l]]$n)[idx[, l]]; v[is.na(v)] <- 0; v })
  x[, level := fifelse(nn[, 1] >= MINN, 1L, fifelse(nn[, 2] >= MINN, 2L, fifelse(nn[, 3] >= MINN, 3L, 0L)))]
  rate <- function(w) { out <- rep(NA_real_, nrow(x))
    for (l in 1:3) { n <- as.vector(mats[[l]]$n %*% w); d <- as.vector(mats[[l]]$d %*% w); s <- x$level == l; j <- idx[s, l]; out[s] <- ifelse(n[j] > 0, d[j] / n[j], NA) }
    out }
  x[, r := rate(rep(1, length(genes)))]
  sup <- x$level > 0
  cg <- G$gene_ID; gcl <- G$cluster
  per_gene <- function(v) { s <- rowsum(v, x$gene_ID[sup]); o <- s[match(cg, rownames(s)), 1]; o[is.na(o)] <- 0; o }
  O <- per_gene(as.numeric(x$det[sup])); Ex <- per_gene(x$r[sup])
  B <- matrix(NA_real_, NB, 16)
  for (b in 1:NB) { w <- tabulate(sample.int(length(genes), replace = TRUE), length(genes)); rb <- rate(w); rb[sup & is.na(rb)] <- x$r[sup & is.na(rb)]
    eb <- per_gene(rb[sup])
    for (j in 1:8) { ii <- which(gcl == CL[j]); s <- ii[sample.int(length(ii), replace = TRUE)]; B[b, j] <- sum(eb[s]); B[b, 8 + j] <- sum(eb[s]) / sum(O[s]) } }
  q <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)
  res <- rbindlist(lapply(1:8, function(j) { s <- x$cluster == CL[j]; sg <- gcl == CL[j]
    data.table(cluster = CL[j], reference = P, cells_set = if (assess) "assessable (>= 3 expected reads)" else "all expressed",
      cells = sum(s), observed_all = sum(x$det[s]), cells_supported = sum(s & sup), observed = sum(O[sg]), expected = sum(Ex[sg]), expected_lo = q(B[, j])[1], expected_hi = q(B[, j])[2],
      pct_of_observed = 100 * sum(Ex[sg]) / sum(O[sg]), pct_lo = 100 * q(B[, 8 + j])[1], pct_hi = 100 * q(B[, 8 + j])[2],
      cells_matched_library = mean(x$level[s] == 1), cells_matched_category = mean(x$level[s] == 2), cells_matched_pooled = mean(x$level[s] == 3), cells_unsupported = mean(x$level[s] == 0),
      detections_unsupported = sum(x$det[s & !sup]), detections_ext_gt450 = sum(x$det[s & x$len > 450])) }))
  res }
B <- rbindlist(lapply(c("ultrastop", "rejected"), function(P) rbind(run(P, FALSE), run(P, TRUE)))); wr(B, "B_call_level_background.tsv")
# ---- effect of the >= 2 sample requirement: negative genes matched to each cluster's FPKM x length mix ----
gstr <- function(d) d[, .(f = median(f), len = len[1], k = sum(det), nE = sum(E)), by = gene_ID][, s := paste(cut(f, c(-Inf, 10, 30, 100, Inf)), lb(len))]
cs <- merge(gstr(L), G[, .(gene_ID, cluster)], by = "gene_ID")
SEL2 <- rbindlist(lapply(c("ultrastop", "rejected"), function(P) { g <- gstr(N[pop == P]); g[nE == 0, s := "never expressed"]
  st <- g[, .(n = .N, p2 = mean(k >= 2), n2 = sum(k >= 2), calls2 = sum(k[k >= 2]), calls = sum(k), cells = sum(nE)), by = s]
  rbindlist(lapply(1:8, function(j) { x <- cs[cluster == CL[j]]; z <- st[match(x$s, st$s)]; ok <- !is.na(z$n) & z$n >= 10
    ok2 <- ok & z$n2 > 0
    data.table(cluster = CL[j], reference = P, genes = nrow(x), genes_supported = sum(ok), neg_gene_pass_ge2_matched = mean(z$p2[ok]),
      calls_per_expressed_cell_all_neg = sum(z$calls[ok]) / sum(z$cells[ok]), calls_per_passing_neg_gene = mean(z$calls2[ok2] / z$n2[ok2]),
      observed_calls_per_gene = mean(x$k[ok2]), genes_with_passing_neg_match = sum(ok2)) })) }))
wr(SEL2, "B_selection_ge2.tsv")
# ---- A: tier-weighted reference estimate ----
tv <- data.table(tier = paste0("T", 1:4), fdr = c(0.059, 0.230, 0.726, 0.979), lo = c(0.028, 0.169, 0.631, 0.933), hi = c(0.095, 0.292, 0.816, 1.000))
A <- merge(G, tv, by = "tier")
A <- A[, .(genes = .N, T1 = sum(tier == "T1"), T2 = sum(tier == "T2"), T3 = sum(tier == "T3"), conserved = sum(conserved), validated = sum(validated),
           ref_validated0 = sum(fdr * !validated) / .N, lo = sum(lo * !validated) / .N, hi = sum(hi * !validated) / .N, ref_tier_only = mean(fdr),
           ref_nonconserved_nonvalidated_genes = sum(!validated & !conserved)), by = cluster][order(cluster)]
wr(A, "A_tier_reference.tsv")
# ---- C: negative-reference genes under the same selection, block rule, encoding and distance ----
code <- function(d) fifelse(!d$E, 1, fifelse(d$det, 10, fifelse(d$ex < 3, 2, 3)))
mat <- function(d, genes) { x <- matrix(1, length(genes), length(libs), dimnames = list(genes, libs)); x[cbind(match(d$gene_ID, genes), match(d$library, libs))] <- code(d); x }
X <- mat(L, G$gene_ID)
chk <- fread(file.path(S15, "matrix_state_lenGAM.tsv.gz")); Y <- as.matrix(chk[, -1])[match(G$gene_ID, chk$gene_ID), libs]; Y[Y >= 4] <- 10; stopifnot(all(X == Y))
broadf <- function(x) rowSums(sapply(CATS, function(cc) rowMeans(x[, cat_of == cc, drop = FALSE] != 1) >= 0.5)) >= 4
stopifnot(identical(unname(broadf(X)), G$block == "broad"))
blk <- G$block[match(CL, G$cluster)]
cen <- t(sapply(CL, function(k) colMeans(X[G$cluster == k, , drop = FALSE])))
dmat <- function(x, cm, j) sqrt(sapply(1:nrow(cm), function(i) rowSums(sweep(x[, j, drop = FALSE], 2, cm[i, j])^2)))
nearest <- function(x, br, cm, j = seq_along(libs)) { d <- matrix(dmat(x, cm, j), nrow(x), nrow(cm)); d[outer(br, blk == "broad", "!=")] <- Inf; list(i = max.col(-d, ties.method = "first"), d = d) }
# how well nearest-centroid recovers the real cluster genes (leave-one-out)
own <- match(G$cluster, CL)
loo <- sapply(seq_len(nrow(X)), function(g) { cm <- cen; k <- own[g]; mm <- which(G$cluster == CL[k]); cm[k, ] <- colMeans(X[setdiff(mm, g), , drop = FALSE]); nearest(X[g, , drop = FALSE], G$block[g] == "broad", cm)$i })
d_own <- dmat(X, cen, seq_along(libs))[cbind(seq_len(nrow(X)), own)]; q95 <- tapply(d_own, factor(G$cluster, CL), quantile, .95)
idxB <- replicate(NBL, unlist(lapply(split(seq_along(libs), cat_of), function(j) j[sample.int(length(j), length(j), TRUE)])), simplify = FALSE)
CC <- rbindlist(lapply(c("ultrastop", "rejected"), function(P) { d <- N[pop == P]; pg <- d[, .(k = sum(det)), by = gene_ID][k >= 2, gene_ID]
  x <- mat(d[gene_ID %in% pg], pg); br <- broadf(x); n0 <- nearest(x, br, cen); d1 <- n0$d[cbind(seq_along(pg), n0$i)]
  d2 <- apply(n0$d, 1, function(z) sort(z)[2])
  votes <- matrix(0, length(pg), 8); for (j in idxB) { z <- nearest(x, br, cen, j)$i; votes[cbind(seq_along(pg), z)] <- votes[cbind(seq_along(pg), z)] + 1 }
  votes <- votes / NBL
  data.table(reference = P, gene_ID = pg, block = ifelse(br, "broad", "restricted"), n_detected = rowSums(x == 10), cluster = CL[n0$i], distance = d1, margin_ratio = d2 / d1,
             within_cluster_95pct = d1 <= q95[n0$i], assignment_support = votes[cbind(seq_along(pg), n0$i)], as.data.table(setNames(as.data.frame(votes), paste0("vote_", CL)))) }))
wr(CC, "C_negative_gene_assignments.tsv")
Cs <- CC[, .(assigned = .N, within_spread = sum(within_cluster_95pct), median_support = median(assignment_support), confident_ge0.8 = sum(assignment_support >= 0.8)), by = .(reference, cluster)]
fr <- CC[, lapply(.SD, sum), by = reference, .SDcols = paste0("vote_", CL)]
Cs <- merge(CJ(reference = c("ultrastop", "rejected"), cluster = CL), Cs, by = c("reference", "cluster"), all.x = TRUE)
Cs[, expected_from_votes := mapply(function(r, c) fr[reference == r][[paste0("vote_", c)]], reference, cluster)]
Cs[is.na(assigned), `:=`(assigned = 0L, within_spread = 0L, confident_ge0.8 = 0L)]
Cs[, share_of_passing := assigned / sum(assigned), by = reference]; wr(Cs, "C_negative_cluster_summary.tsv")
L00 <- data.table(cluster = CL, genes = as.vector(table(factor(G$cluster, CL))), loo_nearest_centroid_correct = as.vector(tapply(loo == own, factor(G$cluster, CL), mean)), within_distance_q95 = as.vector(q95))
wr(L00, "C_assignment_check.tsv")
# ---- one summary table per cluster ----
w <- function(P, set) { z <- B[reference == P & grepl(set, cells_set)][order(cluster)]; z[, .(fmt = sprintf("%.1f (%.1f-%.1f)", expected, expected_lo, expected_hi), pct = sprintf("%.1f%% (%.1f-%.1f)", pct_of_observed, pct_lo, pct_hi), obs = observed)] }
u <- w("ultrastop", "all"); r <- w("rejected", "all"); ua <- w("ultrastop", "assess"); ra <- w("rejected", "assess")
neg <- function(P) Cs[reference == P][order(cluster), sprintf("%d (within spread %d, support>=0.8 %d)", assigned, within_spread, confident_ge0.8)]
SUM <- data.table(cluster = CL, block = blk, genes = A$genes, T1_T2_T3 = paste(A$T1, A$T2, A$T3, sep = "/"), conserved_pct = round(100 * A$conserved / A$genes), validated = A$validated,
  A_reference_estimate_pct = sprintf("%.1f (%.1f-%.1f)", 100 * A$ref_validated0, 100 * A$lo, 100 * A$hi),
  observed_detections = B[reference == "ultrastop" & grepl("all", cells_set)][order(cluster), observed_all],
  observed_supported_detections = u$obs, expected_ultrastop = u$fmt, pct_obs_ultrastop = u$pct, expected_rejected = r$fmt, pct_obs_rejected = r$pct,
  assessable_observed = ua$obs, assessable_pct_ultrastop = ua$pct, assessable_pct_rejected = ra$pct,
  neg_pattern_ultrastop = neg("ultrastop"), neg_pattern_rejected = neg("rejected"))
wr(SUM, "SUMMARY_per_cluster.tsv")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
options(width = 250)
print(SUM[, 1:8]); print(SUM[, c(1, 9:16)]); print(SUM[, c(1, 17:18)]); print(B[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z), .SDcols = c("cluster", "reference", "cells_set", "cells", "observed_all", "observed", "cells_matched_library", "cells_matched_category", "cells_matched_pooled", "cells_unsupported", "detections_unsupported", "detections_ext_gt450")])
print(SEL2); print(L00); print(CC[, .(passing = .N, broad = sum(block == "broad"), median_support = median(assignment_support), within = mean(within_cluster_95pct), median_margin = median(margin_ratio), median_det = median(n_detected)), by = reference]); print(A)
