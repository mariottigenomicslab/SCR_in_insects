#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage10_BG3_heatmaps/stage10_bg3_heatmaps.R; changed: file paths, and left out: the draft clustering and heatmaps. Run by run.sh (from <out>/work).
# Stage 10 (EXPLORATORY, category 3): BG3 (classifier-rejected background) calls on the Figure 5 candidate pool; support analysis; simple k=7 heatmaps.
# BG3 = NB background score > q  AND coverage, drop-off, footprint-position, FPKM>=0.1 criteria (no learned SCR-rate bounds); S additionally needs CDS FPKM >= 10.
# q = 0.97 is the stage-9 operating point (matched to REF >= 3 libraries conserved recovery); it is NOT re-tuned here.
# The NB fit is re-run (stage-9 code and seed; predictions were not saved) and checked against the stored stage-9 results.
# Run from the project root (about 1 min): R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/stage10_bg3_heatmaps.R
suppressPackageStartupMessages({ library(data.table); library(ComplexHeatmap); library(circlize); library(dendextend); library(grid) })
S9 <- "scripts/"; OUT10 <- "chain/fig5_stage10_BG3_heatmaps"; Q <- 0.97; K <- 7
wr <- function(x, f) fwrite(x, file.path(OUT10, "tables", f), sep = "\t")
# ---- 1. stage-9 NB models (code evaluated up to, not including, its first file write) ----
src <- readLines(paste0(S9, "stage9_bg2_bg3.R")); eval(parse(text = src[1:(grep("^fwrite\\(rbindlist\\(fi\\)", src) - 1)]))
OUT <- OUT10; mR <- m; stopifnot(identical(P, "R"))          # last model of the stage-9 loop = full fit on all classifier-rejected rows
g <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")
cf <- readRDS("chain/fig5_stage6_tier_filter/work/upstream_full/c_full_prefilter.rds")
o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds")
chk9 <- a[ref_S | TRUE, .N, by = gene_ID]
# stage-9 reproduction check (gene level, >= 2 S libraries, level 0.97)
nn <- a[base3 & S & nb_R > Q, .N, by = gene_ID][N >= 2, gene_ID]
rep9 <- c(conserved = mean(unique(a[pop == "conserved SCR", gene_ID]) %in% nn), ultra_raw = mean(unique(a[pop == NEG[["U"]], gene_ID]) %in% nn), rej_raw = mean(unique(a[pop == NEG[["R"]], gene_ID]) %in% nn))
st9 <- fread("chain/fig5_stage9_background_adjusted_calls/tables/B2_T4_methods_at_matched_recovery.tsv")[match_to == "REF >=3 libs" & background == "R" & method == "BG3"]
stopifnot(st9$level == Q, all(abs(rep9 - unlist(st9[, .(conserved, ultra_raw, rej_raw)])) < 1e-9))
# ---- 2. rows for every candidate gene (the stage-9 cache lacks 435 of them), same columns and thresholds ----
V <- "inputs"; C21 <- file.path(V, "compute/c21_fig5")
cols <- c("Custom.file.name", "transcript_id", "gene_ID", "expression", "length", "RT_rate", "drop_off", "percentage_of_non_zero_bp",
          "index_of_first_nonzero", "first_quartile_of_the_length", "index_of_last_nonzero", "last_quartile_of_the_length")
b <- fread(file.path(C21, "FPKM_not_log_ribo_plastid.tsv"), select = cols)[transcript_id %in% g$transcript_id & Custom.file.name %in% colnames(cf)]
fm <- fread(file.path(C21, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"),
            select = c("transcript_id", "Custom.file.name", "orf", "expression"))[orf == "main_orf"]
fm <- unique(fm[, .(transcript_id, Custom.file.name, f_main = as.numeric(expression))], by = c("transcript_id", "Custom.file.name"))
b <- merge(b, fm, by = c("transcript_id", "Custom.file.name"), all.x = TRUE); b[is.na(f_main), f_main := 0]
stopifnot(!anyDuplicated(b, by = c("transcript_id", "Custom.file.name")))
b[, len_ext := length]; Ls <- fread("chain/fig5_stage7_call_confidence/ultrastop/tables/V2_effective_library_size_calibration.tsv"); Leff <- setNames(Ls$Leff, Ls$Custom.file.name)
b[, n_ext := expression * length * Leff[Custom.file.name] / 1e9]; int_frac <- mean(abs(b$n_ext - round(b$n_ext)) < 1e-6); cat("integer footprint counts (candidate rows):", int_frac, "\n"); stopifnot(int_frac == 1); b[, n_ext := round(n_ext)]
for (v in c("index_of_first_nonzero", "index_of_last_nonzero")) set(b, j = v, value = suppressWarnings(as.numeric(b[[v]])))
dc <- as.data.table(o$df_calls)
cur <- unique(dc[expression > 0, .(expression, RT_min_learned, RT_max_learned, percetagemin_learned, RT_dropoff_max)])[order(expression)][, lapply(.SD, mean), by = expression]
for (v in c("RT_min_learned", "RT_max_learned", "percetagemin_learned", "RT_dropoff_max")) set(b, j = v, value = approx(log(cur$expression), cur[[v]], log(pmax(b$expression, 1e-9)), rule = 2)$y)
b[, base3 := (percentage_of_non_zero_bp >= percetagemin_learned) & (drop_off <= RT_dropoff_max) & (expression >= 0.1) &
             (first_quartile_of_the_length >= index_of_first_nonzero) & (index_of_last_nonzero >= last_quartile_of_the_length)]
b[is.na(base3), base3 := FALSE]; b[, ref := base3 & RT_rate >= RT_min_learned & RT_rate <= RT_max_learned]; b[, E := f_main >= 10]
b[, `:=`(logF = log(f_main + 0.1), logL = log(len_ext), logD = log(Leff[Custom.file.name]), lib = factor(Custom.file.name, levels = levels(a$lib)))]
stopifnot(!anyNA(b$lib), !anyNA(b$logD))
# ---- 3. scores: clamped (stage 9) plus two diagnostics; support flag ----
rF <- mR$rF; rL <- mR$rL
b[, `:=`(outF = logF < rF[1] | logF > rF[2], outL = logL < rL[1] | logL > rL[2])][, unsupported := outF | outL]
nbp <- function(d, mode) {            # mode: clamp = stage 9; lencorr = clamped smooths but true length offset; free = no clamping
  e <- copy(d); if (mode != "free") e[, `:=`(logF = pmin(pmax(logF, rF[1]), rF[2]), logL = pmin(pmax(logL, rL[1]), rL[2]))]
  mu <- as.numeric(predict(mR$f, e, type = "response", discrete = FALSE));   # exact: independent of the rows scored together
  if (mode == "lencorr") mu <- mu * exp(d$logL - e$logL)
  fifelse(d$n_ext > 0, 1 - pnbinom(d$n_ext - 1, size = mR$th, mu = mu, lower.tail = FALSE), 0) }
for (md in c("clamp", "lencorr", "free")) { set(b, j = paste0("s_", md), value = nbp(b, md)); set(a, j = paste0("s_", md), value = nbp(a, md)) }
a[, `:=`(outF = logF < rF[1] | logF > rF[2], outL = logL < rL[1] | logL > rL[2])][, unsupported := outF | outL]
b[, bg3 := base3 & s_clamp > Q][, `:=`(fb = fifelse(unsupported, ref, bg3), lc = base3 & s_lencorr > Q, fr = base3 & s_free > Q)]
b[, cds_id := g$cds_id[match(transcript_id, g$transcript_id)]]
# validate: REF state rebuilt from rows equals the stage-6 matrix
state <- function(call) { x <- matrix(1, nrow(cf), ncol(cf), dimnames = dimnames(cf)); ij <- cbind(match(b$cds_id, rownames(cf)), match(b$Custom.file.name, colnames(cf)))
  x[ij] <- ifelse(!b$E, 1, ifelse(call, 10, 2)); x }
M <- list(REF = state(b$ref), BG3 = state(b$bg3), FB = state(b$fb), LC = state(b$lc), FR = state(b$fr))
cat("REF state cells differing from stage-6 matrix:", sum(M$REF != cf), "of", length(cf), "\n"); stopifnot(all(M$REF == cf))
wr(b[, .(cds_id, gene_ID, Custom.file.name, E, len_ext, f_main, n_ext, unsupported, outL, outF, base3, REF_call = ref, BG3_score = round(s_clamp, 5), BG3_call = bg3, fallback_call = fb, lencorr_call = lc)], "bg3_predictions_candidates.tsv.gz")
wr(data.table(variable = c("extension length (nt)", "CDS FPKM"), min = c(exp(rL[1]), exp(rF[1]) - .1), max = c(exp(rL[2]), exp(rF[2]) - .1)), "support_range.tsv")
# ---- 3b. checks against stage 9, why 435 genes were not cached, saved model and predictions for all 2,377 candidates ----
j <- merge(b[, .(transcript_id, Custom.file.name, s_b = s_clamp, n_b = n_ext, ref_b = ref, base_b = base3)], a[pop != NEG[["U"]], .(transcript_id, Custom.file.name, s_a = s_clamp, n_a = n_ext, ref_a = call, base_a = base3, nb_R)], by = c("transcript_id", "Custom.file.name"))
flip <- a[pop != NEG[["R"]], .(base = base3 & S, new = s_clamp > Q, old = nb_R > Q, d = abs(s_clamp - nb_R * 1), n_ext)]
chk <- data.table(check = c("shared candidate x library rows", "new rows vs stage-9 rows: max |score difference| (exact prediction)", "rows differing in footprint count", "rows differing in REF call or other criteria",
    "exact vs stage-9 discretised prediction: max |score difference| (rows with reads, non-rejected)", "eligible rows (non-rejected)", "eligible rows whose BG3 call differs from stage 9"),
  value = c(nrow(j), max(abs(j$s_b - j$s_a)), sum(j$n_a != j$n_b), sum(j$ref_a != j$ref_b | j$base_a != j$base_b), flip[n_ext > 0, max(d)], sum(flip$base), flip[, sum(base & new != old)]))
sup9 <- fread("chain/fig5_stage9_background_adjusted_calls/tables/B2_T8_support_extrapolation.tsv")[background == "R" & method == "BG3"]
sup10 <- a[base3 & S & nb_R > Q, .(calls10 = .N, outside10 = mean(unsupported)), by = pop]; s9 <- merge(sup9[, .(pop, calls, outside_NB_training_range)], sup10, by = "pop")
chk <- rbind(chk, data.table(check = paste("stage-9 vs now: BG3 calls and fraction outside support,", s9$pop, "(difference)"), value = abs(s9$calls - s9$calls10) + abs(s9$outside_NB_training_range - s9$outside10)))
wr(chk, "stage9_reproduction_checks.tsv"); print(chk); stopifnot(chk$value[2] < 1e-8, chk$value[3:4] == 0, all(tail(chk$value, nrow(s9)) < 1e-8), chk$value[7] / chk$value[6] < 0.005)
uu <- g[!gene_ID %in% a$gene_ID]; cons0 <- unique(a[pop == "conserved SCR", gene_ID]); stopifnot(!any(uu$gene_ID %in% cons0), !any(uu$screen %in% c("0rep", "1rep", "2reps")), !any(uu$validation == "validated"), !any(uu$evidence))
wr(uu[, .(genes = .N), by = .(tier, screen, validation, evidence)], "genes_not_in_stage9_cache.tsv")
saveRDS(list(fit = mR$f, theta = mR$th, range_logF = rF, range_logL = rL, q = Q, library_levels = levels(a$lib), Leff = Leff,
  note = "BG3: S = E & coverage/drop-off/footprint-position/FPKM>=0.1 & (n_ext>0) & pnbinom score > q; logF=log(CDS FPKM+0.1), logL=log(extension nt), logD=log(Leff); predictors clamped to the training range"),
  file.path(OUT10, "model_BG3_rejected_background.rds"))
sc <- fread(file.path(V, "tables/c06_scoring/scored_candidates_T3.tsv")); stopifnot(nrow(sc) == 2377)
al <- fread(file.path(C21, "FPKM_not_log_ribo_plastid.tsv"), select = cols)[transcript_id %in% sc$transcript_id & Custom.file.name %in% colnames(cf)]
al <- merge(al, fm, by = c("transcript_id", "Custom.file.name"), all.x = TRUE); al[is.na(f_main), f_main := 0]
al[, `:=`(len_ext = length, n_ext = round(expression * length * Leff[Custom.file.name] / 1e9))]
for (v in c("index_of_first_nonzero", "index_of_last_nonzero")) data.table::set(al, j = v, value = suppressWarnings(as.numeric(al[[v]])))
for (v in c("RT_min_learned", "RT_max_learned", "percetagemin_learned", "RT_dropoff_max")) data.table::set(al, j = v, value = approx(log(cur$expression), cur[[v]], log(pmax(al$expression, 1e-9)), rule = 2)$y)
al[, base3 := (percentage_of_non_zero_bp >= percetagemin_learned) & (drop_off <= RT_dropoff_max) & (expression >= 0.1) & (first_quartile_of_the_length >= index_of_first_nonzero) & (index_of_last_nonzero >= last_quartile_of_the_length)]
al[is.na(base3), base3 := FALSE]
al[, `:=`(E = f_main >= 10, REF_criteria = base3 & RT_rate >= RT_min_learned & RT_rate <= RT_max_learned, logF = log(f_main + 0.1), logL = log(len_ext), logD = log(Leff[Custom.file.name]), lib = factor(Custom.file.name, levels = levels(a$lib)))]
al[, `:=`(unsupported = logF < rF[1] | logF > rF[2] | logL < rL[1] | logL > rL[2], BG3_score = nbp(al, "clamp"))]
al[, `:=`(REF_S = E & REF_criteria, BG3_S = E & base3 & BG3_score > Q)]
wr(al[, .(transcript_id, gene_ID, Custom.file.name, in_fig5_pool = transcript_id %in% g$transcript_id, E, f_main, len_ext, n_ext, unsupported, base3, BG3_score = signif(BG3_score, 6), REF_criteria, REF_S, BG3_S)], "bg3_predictions_all_candidates.tsv.gz")
ps <- al[, .(libs_with_row = .N, expressed_libs = sum(E), SCR_libs_REF = sum(REF_S), SCR_libs_BG3 = sum(BG3_S), unsupported_libs = sum(unsupported), len_ext = len_ext[1]), by = .(transcript_id, gene_ID)]
wr(ps, "bg3_per_gene_all_candidates.tsv")
cat("candidates:", nrow(sc), "| with per-library metrics:", nrow(ps), "| rows:", nrow(al), "\n"); print(chk); print(fread(file.path(OUT10, "tables/genes_not_in_stage9_cache.tsv")))
stopifnot(all(ps[transcript_id %in% g$transcript_id][match(g$transcript_id, transcript_id), SCR_libs_BG3] == rowSums(M$BG3 == 10)[g$cds_id]))
# ---- 4. support analysis (all stage-9 populations; rows with CDS FPKM >= 10) ----
a[, `:=`(c_REF = ref_S, c_BG3 = base3 & S & s_clamp > Q, c_FB = S & fifelse(unsupported, call, base3 & s_clamp > Q), c_LC = base3 & S & s_lencorr > Q, c_FR = base3 & S & s_free > Q)]
sup <- a[S == TRUE, .(rows = .N, genes = uniqueN(gene_ID), rows_with_reads = sum(n_ext > 0), outL = sum(outL), outF = sum(outF), REF_calls = sum(c_REF), BG3_clamp = sum(c_BG3), BG3_lencorr = sum(c_LC), BG3_free = sum(c_FR),
  REF_calls_kept_by_clamp = sum(c_REF & c_BG3) / sum(c_REF), nbscore_above_q_clamp = mean(s_clamp > Q), nbscore_above_q_lencorr = mean(s_lencorr > Q), nbscore_above_q_free = mean(s_free > Q)),
  by = .(pop, support = fcase(!unsupported, "inside", logL > rL[2], "outside: >450 nt", logL < rL[1], "outside: <18 nt", default = "outside: CDS FPKM"))][order(pop, support)]
wr(sup, "support_inside_outside_rows.tsv")
# gene level, >= 2 S libraries, negatives matched to the conserved expression x length mix (stage-9 definition)
gp <- unique(a[, .(gene_ID, pop)]); gs <- a[, .(medF = median(f_main), L = len_ext[1], outside = len_ext[1] > exp(rL[2]) + 1e-6 | len_ext[1] < exp(rL[1]) - 1e-6), by = gene_ID]
gs[, stratum := paste(cut(medF, c(-Inf, 1, 10, 30, 100, Inf)), cut(L, c(0, 30, 60, 150, Inf)))]; gp <- merge(gp, gs, by = "gene_ID")
cw <- gp[pop == "conserved SCR", .N, by = stratum][, w := N / sum(N)]
glev <- rbindlist(lapply(c("REF", "BG3", "FB", "LC", "FR"), function(mt) { n <- a[a[[paste0("c_", mt)]], .N, by = gene_ID]
  rbindlist(lapply(c(2, 3), function(k) { x <- copy(gp)[, pass := gene_ID %in% n[N >= k, gene_ID]]
    mat <- function(p) { r <- merge(cw, x[pop == p, .(r = mean(pass)), by = stratum], by = "stratum"); sum(r$w * r$r) / sum(r$w) }
    data.table(method = mt, min_libs = k, conserved = x[pop == "conserved SCR", mean(pass)], conserved_len_inside = x[pop == "conserved SCR" & !outside, mean(pass)], conserved_len_outside = x[pop == "conserved SCR" & outside, mean(pass)],
      ultra_raw = x[pop == NEG[["U"]], mean(pass)], rejected_raw = x[pop == NEG[["R"]], mean(pass)], ultra_len_inside = x[pop == NEG[["U"]] & !outside, mean(pass)], ultra_len_outside = x[pop == NEG[["U"]] & outside, mean(pass)],
      ultra_matched = mat(NEG[["U"]]), rejected_matched = mat(NEG[["R"]]), n_ultra_len_outside = x[pop == NEG[["U"]] & outside, .N], n_cons_len_outside = x[pop == "conserved SCR" & outside, .N]) })) }))
wr(glev, "support_gene_level.tsv")
# held-out check of the threshold choice: pick the level on half of the conserved genes, evaluate on the other half (200 splits)
set.seed(10); qs <- c(seq(.5, .99, .01), .995, .999); cg <- gp[pop == "conserved SCR", gene_ID]
hit <- sapply(qs, function(q) cg %in% a[base3 & S & s_clamp > q, .N, by = gene_ID][N >= 2, gene_ID]); r3 <- cg %in% a[ref_S == TRUE, .N, by = gene_ID][N >= 3, gene_ID]
ho <- rbindlist(lapply(1:200, function(i) { tr <- sample(length(cg), length(cg) %/% 2); j <- max(which(colMeans(hit[tr, , drop = FALSE]) >= mean(r3[tr]))); data.table(q = qs[j], BG3_heldout = mean(hit[-tr, j]), REF3_heldout = mean(r3[-tr])) }))
wr(ho[, .(splits = .N, q_median = median(q), q_lo = quantile(q, .025), q_hi = quantile(q, .975), BG3_heldout = mean(BG3_heldout), REF3_heldout = mean(REF3_heldout))], "threshold_heldout_split.tsv")
