#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage15_length_GAM_uniform_filter/stage15b_calls.R; changed: file paths, and left out: the draft heatmaps and printed summaries. Run by run.sh (from <out>/work).
# Stage 15b (EXPLORATORY, category 3): calls with expression+length GAM thresholds, uniform >=2-sample gene selection, Stage 13 clustering; configs A-D.
suppressPackageStartupMessages({ library(data.table); library(mgcv); library(splines); library(ComplexHeatmap); library(dendextend); library(grid) })
OUT <- "chain/fig5_stage15_length_GAM_uniform_filter"; wr <- function(x, f) fwrite(x, file.path(OUT, "tables", f), sep = "\t")
load(file.path(OUT, "tables/gam_functions.RData")); source("scripts/hybrid_thresholds.R")   # S35: hybrid thresholds
V <- "inputs"; PTH <- 0.05; RATE <- 0.070; K <- 7
# ---- candidates and annotation ----
sc <- fread(file.path(V, "tables/c06_scoring/scored_candidates_T3.tsv"), select = c("transcript_id", "gene_ID", "symbol", "final_score")); stopifnot(nrow(sc) == 2377, !anyDuplicated(sc$gene_ID))
IN <- "inputs/scr-fig4_input"; src <- readLines("scripts/stage6_select.R")
suppressPackageStartupMessages(library(dplyr)); eval(parse(text = src[grep("^# reporter screen", src):grep("^dismissed <-", src)])); detach("package:dplyr")
sc[, `:=`(tier = fcase(final_score >= 12, "T1", final_score >= 9, "T2", final_score >= 6, "T3", default = "T4"), screen = scr$screen[match(gene_ID, scr$gene_ID)],
          validated = gene_ID %in% confirmed)][is.na(screen), screen := "untested"]
# ---- per-library rows ----
cols <- c("Custom.file.name", "transcript_id", "expression", "length", "drop_off", "percentage_of_non_zero_bp", "index_of_first_nonzero", "first_quartile_of_the_length", "index_of_last_nonzero", "last_quartile_of_the_length")
al <- fread("chain/fig5_stage10_BG3_heatmaps/tables/bg3_predictions_all_candidates.tsv.gz")
po <- fread("chain/fig5_stage10_BG3_heatmaps/tables/bg3_predictions_candidates.tsv.gz")       # Fig. 5 pool rows: the values Stage 13 used
j <- po[al, on = c("gene_ID", "Custom.file.name"), which = FALSE, .(s = x.BG3_score, b = x.base3)]
al[!is.na(j$s), `:=`(BG3_score = j$s[!is.na(j$s)], base3 = j$b[!is.na(j$s)])]
raw <- fread(file.path(V, "compute/c21_fig5/FPKM_not_log_ribo_plastid.tsv"), select = cols)[transcript_id %in% al$transcript_id & Custom.file.name %in% al$Custom.file.name]
n0 <- nrow(al); al <- merge(al, raw, by = c("transcript_id", "Custom.file.name")); stopifnot(nrow(al) == n0, max(abs(al$length - al$len_ext)) == 0)
for (v in c("index_of_first_nonzero", "index_of_last_nonzero")) data.table::set(al, j = v, value = suppressWarnings(as.numeric(al[[v]])))
a9 <- readRDS("chain/s9tmp/a.rds"); a9[, length := len_ext]
# ---- thresholds ----
thr <- function(x) { op <- orig_pred(m0, x); ad <- thr_hybrid(x); ex <- direct(f, x, "expr"); ob <- direct(f, x, "add", "obs")
  pos <- with(x, expression >= 0.1 & first_quartile_of_the_length >= index_of_first_nonzero & index_of_last_nonzero >= last_quartile_of_the_length); pos[is.na(pos)] <- FALSE
  pass <- function(cm, dm) { z <- pos & x$percentage_of_non_zero_bp >= cm & x$drop_off <= dm; z[is.na(z)] <- FALSE; z }
  x[, `:=`(cov_min_orig = op$cov, drop_max_orig = op$drop, cov_min_new = ad$cov, drop_max_new = ad$drop, cov_min_clamp = ad$cov_clamp, drop_max_clamp = ad$drop_clamp)]
  x[, `:=`(b_orig_exact = pass(op$cov, op$drop), b_new = pass(ad$cov, ad$drop), b_covL = pass(ad$cov, op$drop), b_dropExpr = pass(ad$cov, ex$drop), b_obsw = pass(ob$cov, ob$drop),
           gam_len_unsupported = length < sup$L[1] | length > sup$L[2])] }
thr(al); thr(a9)
chk <- data.table(check = c("candidate rows", "saved original base3 differs from exact GAM refit (rows)", "reference-set rows: saved vs exact"), value = c(nrow(al), sum(al$base3 != al$b_orig_exact), sum(a9$base3 != a9$b_orig_exact)))
al[, b_orig := base3]; a9[, b_orig := base3]
al[, `:=`(p = 1 - BG3_score, expected_reads = RATE * (f_main + 0.01) * len_ext * { Ls <- fread("chain/fig5_stage7_call_confidence/ultrastop/tables/V2_effective_library_size_calibration.tsv"); Ls$Leff[match(Custom.file.name, Ls$Custom.file.name)] } / 1e9)]
VAR <- c("orig", "new", "covL", "dropExpr", "obsw")
for (v in VAR) data.table::set(al, j = paste0("det_", v), value = al$E & al[[paste0("b_", v)]] & al$n_ext > 0 & al$p < PTH)
st <- function(det) { lv <- fifelse(al$unsupported, 7L, fifelse(al$p < 1e-3, 6L, fifelse(al$p < 1e-2, 5L, 4L))); fifelse(!al$E, 1L, fifelse(det, lv, fifelse(al$expected_reads < 3, 2L, 3L))) }
for (v in VAR) data.table::set(al, j = paste0("st_", v), value = st(al[[paste0("det_", v)]]))
# ---- matrices (columns in the V06 / Stage 13 sample order) ----
raw6 <- read.table(file.path(V, "figures/fig5_work_k7s4_SELML_sepnorm_annot/upstream/matirx_for_heatmap_8_and_more_version2.tsv"), check.names = FALSE)
libs <- colnames(raw6); hcc <- hclust(dist(t(as.matrix(raw6))), "ward.D2")
meta <- al[, .(n = .N), by = transcript_id]; sc <- sc[transcript_id %in% meta$transcript_id]; sc <- sc[order(match(gene_ID, fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")$gene_ID), tier, -final_score, gene_ID)]   # Stage 13 row order first (Ward ties depend on it)
mat <- function(col, fill = NA) { x <- dcast(al, transcript_id ~ Custom.file.name, value.var = col); m <- as.matrix(x[, ..libs]); rownames(m) <- x$transcript_id; m <- m[sc$transcript_id, ]; rownames(m) <- sc$gene_ID
  if (!is.na(fill)) m[is.na(m)] <- fill; m }
M <- lapply(setNames(VAR, VAR), function(v) mat(paste0("st_", v), fill = 1L))          # a missing gene x library row = not expressed
nS <- sapply(M, function(x) rowSums(x >= 4))
sc[, `:=`(main_orf_rows_expressed = rowSums(M$orig >= 2), nSCR_orig = nS[, "orig"], nSCR_new = nS[, "new"])]
# ---- gene sets ----
g6 <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv"); stopifnot(all(g6$gene_ID %in% sc$gene_ID))
pool <- sc$gene_ID %in% g6$gene_ID; a9c <- unique(a9[pop == "conserved SCR", gene_ID]); sc[, `:=`(conserved = gene_ID %in% a9c, in_stage13_pool = pool)]
tierrule <- function(v) pool & ((sc$tier == "T1" & nS[, v] >= 1) | (sc$tier == "T2" & nS[, v] >= 3) | sc$screen %in% c("1rep", "2reps") | sc$validated)
uni <- function(v) nS[, v] >= 2 | sc$validated
SEL <- list(A = tierrule("orig"), B = uni("orig"), C = tierrule("new"), D = uni("new")); VV <- c(A = "orig", B = "orig", C = "new", D = "new")
s13 <- fread("chain/fig5_stage13_final_states/tables/T9_gene_clusters.tsv")[set == "BG3 reselected" & ref_rate == 0.07 & insufficient_coded_as == "missing"]
stopifnot(setequal(s13$gene_ID, sc$gene_ID[SEL$A]))
for (n in names(SEL)) sc[, paste0("in_", n) := SEL[[n]]]
allC <- length(a9c); val_all <- confirmed
cnt <- rbindlist(lapply(names(SEL), function(n) { s <- SEL[[n]]; v <- VV[[n]]; x <- M[[v]][s, ]; gg <- sc[s]
  data.table(config = n, gam = v, rule = if (n %in% c("A", "C")) "tier rule + hits/validated" else ">=2 samples + validated", genes = sum(s), T1 = sum(gg$tier == "T1"), T2 = sum(gg$tier == "T2"), T3 = sum(gg$tier == "T3"), T4 = sum(gg$tier == "T4"),
    genes_from_stage13_pool = sum(s & pool), conserved = sum(gg$conserved), conserved_pct = round(100 * mean(gg$conserved), 1), conserved_with_features = sum(sc$conserved), conserved_total = allC,
    hits_2rep = sum(gg$screen == "2reps"), hits_1rep = sum(gg$screen == "1rep"), screen_nonhits = sum(gg$screen == "0rep"), validated = sum(gg$validated), validated_below_2_samples = sum(gg$validated & nS[s, v] < 2),
    SCR_detected_cells = sum(x >= 4), detected_ext_gt450 = sum(x == 7), genes_no_detection = sum(rowSums(x >= 4) == 0), expressed_cells = sum(x >= 2), insufficient_cells = sum(x == 2), not_detected_cells = sum(x == 3)) }))
wr(cnt, "T1_gene_counts.tsv")
grp <- list(`2-rep hits` = sc$screen == "2reps", `1-rep hits` = sc$screen == "1rep", validated = sc$validated, `screen non-hits` = sc$screen == "0rep" & !sc$validated, conserved = sc$conserved)
wr(rbindlist(lapply(names(grp), function(k) { s <- grp[[k]]; data.table(group = k, with_features = sum(s), in_stage13_pool = sum(s & pool), ge1_sample_orig = sum(s & nS[, "orig"] >= 1), ge1_sample_new = sum(s & nS[, "new"] >= 1),
  ge2_orig = sum(s & nS[, "orig"] >= 2), ge2_new = sum(s & nS[, "new"] >= 2), A = sum(s & SEL$A), B = sum(s & SEL$B), C = sum(s & SEL$C), D = sum(s & SEL$D)) })), "T2_recovery.tsv")
chg <- function(a, b) { i <- SEL[[a]] != SEL[[b]]; cbind(from = a, to = b, change = ifelse(SEL[[b]][i], "gained", "lost"), sc[i, .(gene_ID, symbol, tier, conserved, screen, validated, nSCR_orig, nSCR_new, in_stage13_pool)]) }
gl <- rbindlist(list(chg("A", "B"), chg("A", "C"), chg("A", "D"), chg("B", "D"), chg("C", "D"))); wr(gl, "T3_genes_gained_lost.tsv")
wr(gl[, .(genes = .N, conserved = sum(conserved), hits = sum(screen %in% c("1rep", "2reps")), T1 = sum(tier == "T1"), T2 = sum(tier == "T2"), T3 = sum(tier == "T3"), T4 = sum(tier == "T4")), by = .(from, to, change)], "T3b_gained_lost_summary.tsv")
# ---- call changes ----
lb <- function(v) cut(v, c(0, 60, 150, 450, 900, Inf))
cc <- al[E == TRUE, .(expressed = .N, det_orig = sum(det_orig), det_new = sum(det_new), gained = sum(det_new & !det_orig), lost = sum(det_orig & !det_new), det_covL_only = sum(det_covL), det_dropExprOnly = sum(det_dropExpr), det_obsweight = sum(det_obsw)), by = .(len_bin = lb(len_ext))][order(len_bin)]
cc <- rbind(cc, al[E == TRUE, .(len_bin = "all", expressed = .N, det_orig = sum(det_orig), det_new = sum(det_new), gained = sum(det_new & !det_orig), lost = sum(det_orig & !det_new), det_covL_only = sum(det_covL), det_dropExprOnly = sum(det_dropExpr), det_obsweight = sum(det_obsw))])
wr(cc, "T4_call_changes_by_length.tsv")
wr(al[E == TRUE & expression >= 0.1, .(rows = .N, cov_min_orig = median(cov_min_orig), cov_min_new = median(cov_min_new), drop_max_orig = median(drop_max_orig), drop_max_new = median(drop_max_new), outside_gam_length_support = round(mean(gam_len_unsupported), 3)), by = .(len_bin = lb(len_ext))][order(len_bin)], "T4b_threshold_medians_by_length.tsv")
# ---- negative references (p from the saved BG3 model, as in Stage 13) ----
m <- readRDS("chain/fig5_stage10_BG3_heatmaps/model_BG3_rejected_background.rds"); e <- copy(a9)[, `:=`(logF = pmin(pmax(logF, m$range_logF[1]), m$range_logF[2]), logL = pmin(pmax(logL, m$range_logL[1]), m$range_logL[2]))]
a9[, mu := as.numeric(predict(m$fit, e, type = "response", discrete = FALSE))]; rm(e)
a9[, pv := fifelse(n_ext > 0, pnbinom(n_ext - 1, size = m$theta, mu = mu, lower.tail = FALSE), 1)]
POP <- c(`conserved SCR` = "conserved SCR", `ultrastop pseudo-extension` = "ultrastop", `classifier-rejected` = "rejected")
gs <- a9[, .(medF = median(f_main), L = len_ext[1]), by = gene_ID]; gs[, stratum := paste(cut(medF, c(-Inf, 1, 10, 30, 100, Inf)), cut(L, c(0, 30, 60, 150, Inf)))]
gp <- merge(unique(a9[pop %in% names(POP), .(gene_ID, pop)]), gs, by = "gene_ID"); cw <- gp[pop == "conserved SCR", .N, by = stratum][, w := N / sum(N)]
neg <- rbindlist(lapply(VAR, function(v) { a9[, d := S & get(paste0("b_", v)) & n_ext > 0 & pv < PTH]; n <- a9[d == TRUE, .N, by = gene_ID]
  rbindlist(lapply(names(POP), function(pp) { x <- gp[pop == pp]; k <- n$N[match(x$gene_ID, n$gene_ID)]; k[is.na(k)] <- 0L
    mat_ <- function(z) { r <- merge(cw, data.table(stratum = x$stratum, z = z)[, .(r = mean(z)), by = stratum], by = "stratum"); sum(r$w * r$r) / sum(r$w) }
    data.table(gam = v, pop = POP[[pp]], genes = nrow(x), rows_S = a9[pop == pp, sum(S)], spatial_pass = round(a9[pop == pp & S == TRUE, mean(get(paste0("b_", v)))], 4), row_detection = round(a9[pop == pp, sum(d) / sum(S)], 4),
      ge1 = round(mean(k >= 1), 4), ge2 = round(mean(k >= 2), 4), ge1_matched = round(mat_(k >= 1), 4), ge2_matched = round(mat_(k >= 2), 4)) })) }))
wr(neg, "T5_negative_reference_detection.tsv")
wr(rbindlist(lapply(c("orig", "new"), function(v) a9[S == TRUE & pop %in% names(POP), .(rows = .N, spatial_pass = round(mean(get(paste0("b_", v))), 4), detection = round(mean(get(paste0("b_", v)) & n_ext > 0 & pv < PTH), 4)), by = .(pop, len_bin = lb(len_ext))][, gam := v]))[order(pop, len_bin, gam)], "T5b_reference_detection_by_length.tsv")
# ---- Stage 13 clustering: insufficient sampling / not expressed = missing; Ward.D2; k = 7; V06 sample order ----
cat_of <- { o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds"); setNames(as.character(o$my_sample_col$Sample_category), rownames(o$my_sample_col))[libs] }
ari <- function(u, v) { t <- table(u, v); c2 <- function(z) sum(choose(z, 2)); e <- c2(rowSums(t)) * c2(colSums(t)) / choose(sum(t), 2); (c2(t) - e) / ((c2(rowSums(t)) + c2(colSums(t))) / 2 - e) }
perms <- function(v) if (length(v) == 1) list(v) else unlist(lapply(v, function(i) lapply(perms(setdiff(v, i)), function(q) c(i, q))), recursive = FALSE); PM <- do.call(rbind, perms(1:K))
clus <- lapply(setNames(names(SEL), names(SEL)), function(n) { x <- M[[VV[[n]]]][SEL[[n]], ]; scr_ <- ifelse(x >= 4, 2, ifelse(x == 3, 0, NA_real_)); dd <- dist(cbind((x >= 2) * 1, scr_)); stopifnot(!anyNA(dd))
  hc <- hclust(dd, "ward.D2"); cl <- cutree(as.hclust(hc), k = K); cl <- dendextend::cutree(hc, k = K, order_clusters_as_data = FALSE)[rownames(x)]; list(x = x, hc = hc, cl = setNames(as.integer(cl), rownames(x)), d = dd) })
cat("A cells detected:", sum(clus$A$x >= 4), "| ARI A vs saved Stage 13:", ari(s13$cluster, clus$A$cl[s13$gene_ID]), "\n"); stopifnot(sum(clus$A$x >= 4) == 3427, ari(s13$cluster, clus$A$cl[s13$gene_ID]) > 0.999999)                      # Stage 13 reproduced
# label clusters by best overlap with A (A itself keeps Stage 13's reference-matched labels)
ref <- setNames(s13$REF_matched, s13$gene_ID)
for (n in names(clus)) { r <- if (n == "A") ref else setNames(clus$A$map[as.character(clus$A$cl)], names(clus$A$cl)); sh <- intersect(names(r), names(clus[[n]]$cl))
  t <- table(factor(r[sh], 1:K), factor(clus[[n]]$cl[sh], 1:K)); q <- PM[which.max(apply(PM, 1, function(q) sum(t[cbind(1:K, q)]))), ]; clus[[n]]$map <- setNames(1:K, q)[as.character(1:K)]; names(clus[[n]]$map) <- 1:K }
lab <- function(n) setNames(clus[[n]]$map[as.character(clus[[n]]$cl)], names(clus[[n]]$cl))
pr <- list(c("A", "B"), c("A", "C"), c("A", "D"), c("B", "D"), c("C", "D"))
wr(rbindlist(lapply(pr, function(z) { u <- lab(z[1]); v <- lab(z[2]); sh <- intersect(names(u), names(v)); data.table(from = z[1], to = z[2], shared_genes = length(sh), ARI = round(ari(u[sh], v[sh]), 3), same_label_frac = round(mean(u[sh] == v[sh]), 3),
  mean_silhouette_from = round(mean(cluster::silhouette(clus[[z[1]]]$cl, clus[[z[1]]]$d)[, 3]), 3), mean_silhouette_to = round(mean(cluster::silhouette(clus[[z[2]]]$cl, clus[[z[2]]]$d)[, 3]), 3)) })), "T6_cluster_agreement.tsv")
cs <- rbindlist(lapply(names(clus), function(n) { c1 <- clus[[n]]; x <- c1$x; gg <- sc[match(rownames(x), gene_ID)]; L <- lab(n)
  rbindlist(lapply(1:K, function(k) { i <- L == k; y <- x[i, , drop = FALSE]; gk <- gg[i]
    prof <- sapply(sort(unique(cat_of)), function(ct) { z <- y[, cat_of == ct, drop = FALSE]; round(sum(z >= 4) / max(sum(z >= 3), 1), 2) })
    data.table(config = n, cluster = k, genes = sum(i), conserved_pct = round(100 * mean(gk$conserved)), T1 = sum(gk$tier == "T1"), T2 = sum(gk$tier == "T2"), T3T4 = sum(gk$tier %in% c("T3", "T4")), median_detected = as.numeric(median(rowSums(y >= 4))),
      expressed = round(mean(y >= 2), 2), insufficient_of_expressed = round(sum(y == 2) / max(sum(y >= 2), 1), 2), detected_of_assessable = round(sum(y >= 4) / max(sum(y >= 3), 1), 2),
      top_genes = paste(head(gk$symbol[order(-rowSums(y >= 4))], 8), collapse = ","), t(prof)) })) }))
wr(cs, "T7_cluster_summary.tsv")
gc_ <- rbindlist(lapply(names(clus), function(n) data.table(config = n, gene_ID = names(clus[[n]]$cl), cluster = clus[[n]]$cl, label = lab(n))))
wr(merge(gc_, sc[, .(gene_ID, symbol, tier, conserved, screen, validated)], by = "gene_ID")[order(config, label)], "T8_gene_clusters.tsv")
# ---- files for the clustering session (all candidates with per-sample features) ----
wmat <- function(m, f) fwrite(data.table(gene_ID = rownames(m), as.data.table(m)), file.path(OUT, "tables", f), sep = "\t")
wmat(M$orig, "matrix_state_origGAM.tsv.gz"); wmat(M$new, "matrix_state_lenGAM.tsv.gz")
for (z in list(c("BG3_score", "matrix_BG3_score.tsv.gz"), c("f_main", "matrix_canonical_FPKM.tsv.gz"), c("expression", "matrix_extension_FPKM.tsv.gz"), c("expected_reads", "matrix_expected_reads.tsv.gz"), c("n_ext", "matrix_extension_reads.tsv.gz"))) wmat(mat(z[1]), z[2])
al[, sampling_eligible := expected_reads >= 3]
wr(al[, .(gene_ID, transcript_id, library = Custom.file.name, canonical_FPKM = f_main, ext_FPKM = expression, ext_length = len_ext, ext_reads = n_ext, expressed = E, expected_reads, sampling_eligible, BG3_score, bg3_unsupported_length_or_FPKM = unsupported,
  gam_len_unsupported, coverage = percentage_of_non_zero_bp, drop_off, cov_min_orig, drop_max_orig, cov_min_new, drop_max_new, cov_min_clamp, drop_max_clamp, spatial_orig = b_orig, spatial_new = b_new, state_orig = st_orig, state_new = st_new)], "long_gene_library.tsv.gz")
wr(cbind(sc, bg3_len_gt450 = sc$transcript_id %in% al[len_ext > exp(m$range_logL[2]) + 1e-6, transcript_id], gam_len_unsupported = sc$transcript_id %in% al[gam_len_unsupported == TRUE, transcript_id]), "gene_metadata.tsv")
Ls <- fread("chain/fig5_stage7_call_confidence/ultrastop/tables/V2_effective_library_size_calibration.tsv")
wr(data.table(column_order = seq_along(libs), library = libs, category = cat_of, Leff = Ls$Leff[match(libs, Ls$Custom.file.name)], heatmap_leaf_position = match(seq_along(libs), hcc$order)), "sample_metadata.tsv")
wr(data.table(code = 1:7, state = c("not sufficiently expressed (canonical FPKM < 10, or no row)", "insufficient sampling (< 3 expected reads at 0.070)", "SCR not detected", "SCR detected p < 0.05", "SCR detected p < 0.01", "SCR detected p < 0.001", "SCR detected, outside BG3 support")), "state_codes.tsv")
chk <- rbind(chk, data.table(check = c("candidates with per-sample features (of 2377)", "gene x library rows absent (coded not expressed)", "rejected/ultrastop genes among candidates"), value = c(nrow(sc), nrow(sc) * length(libs) - nrow(al), length(intersect(sc$gene_ID, a9[pop %in% c("classifier-rejected", "ultrastop pseudo-extension"), gene_ID])))))
wr(chk, "T0_checks.tsv")
