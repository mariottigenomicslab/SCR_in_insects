#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage9_background_adjusted_calls/stage9_bg2_bg3.R; changed: file paths, and left out: the draft plot and printed summaries. Run by run.sh (from <out>/work).
# Stage 9 BG2/BG3 (EXPLORATORY): negative-binomial background for extension footprint counts (mgcv::bam, nb(), discrete = TRUE), fitted on negative-population rows
# INCLUDING zeros: n_ext ~ library + s(log CDS FPKM) + s(log extension length) + offset(log length + log effective depth). Score = 1 - P(N >= n_obs).
# BG2 = REF call + NB score > q;  BG3 = NB score > q + coverage, drop-off, footprint-position and FPKM>=0.1 criteria, WITHOUT the learned SCR-rate bounds.
# Gene-level 5-fold CV inside each negative population; the other population and all non-training genes get a full fit (cross-population test).
# Reads the cached table; BG1 is recomputed by sourcing the first part of stage9_bg1_percentile.R (5 s) so all methods share one evaluation.
suppressPackageStartupMessages({ library(data.table); library(mgcv); library(ggplot2); library(patchwork) })
src <- readLines("scripts/stage9_bg1_percentile.R"); eval(parse(text = src[1:(grep("^# ---- row-level calibration", src) - 1)]))
OUT <- "chain/fig5_stage9_background_adjusted_calls"; TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures"); NT <- 4
a[, ref_S := call & S]
t0 <- Sys.time(); fi <- list()
nbfit <- function(tr) { f <- bam(n_ext ~ lib + s(logF, k = 6) + s(logL, k = 6) + offset(logL + logD), family = nb(), data = tr, discrete = TRUE, nthreads = NT)
  list(f = f, th = f$family$getTheta(TRUE), rF = range(tr$logF), rL = range(tr$logL)) }
nbscore <- function(m, ev) { e2 <- copy(ev); e2[, `:=`(logF = pmin(pmax(logF, m$rF[1]), m$rF[2]), logL = pmin(pmax(logL, m$rL[1]), m$rL[2]))]
  mu <- as.numeric(predict(m$f, e2, type = "response")); p <- fifelse(ev$n_ext > 0, pnbinom(ev$n_ext - 1, size = m$th, mu = mu, lower.tail = FALSE), 1)
  list(s = 1 - p, ex = ev$logF < m$rF[1] | ev$logF > m$rF[2] | ev$logL < m$rL[1] | ev$logL > m$rL[2]) }
for (P in names(NEG)) {
  pn <- NEG[[P]]; sc <- rep(NA_real_, nrow(a)); ex <- rep(NA, nrow(a)); own <- which(a$pop == pn)
  gl <- unique(a$gene_ID[own]); fo <- setNames(sample(rep(1:5, length.out = length(gl))), gl); ff <- fo[a$gene_ID[own]]
  for (k in 1:5) { m <- nbfit(a[own[ff != k]]); r <- nbscore(m, a[own[ff == k]]); sc[own[ff == k]] <- r$s; ex[own[ff == k]] <- r$ex
    fi[[length(fi) + 1]] <- data.table(background = P, fold = k, train_rows = sum(ff != k), theta = m$th, zero_frac = mean(a$n_ext[own[ff != k]] == 0)) }
  oth <- setdiff(seq_len(nrow(a)), own); m <- nbfit(a[own]); r <- nbscore(m, a[oth]); sc[oth] <- r$s; ex[oth] <- r$ex
  fi[[length(fi) + 1]] <- data.table(background = P, fold = 0L, train_rows = length(own), theta = m$th, zero_frac = mean(a$n_ext[own] == 0))
  set(a, j = paste0("nb_", P), value = sc); set(a, j = paste0("nbex_", P), value = ex); cat("NB background", P, "done", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n") }
fwrite(rbindlist(fi), file.path(TAB, "B2_T1_nb_fits.tsv"), sep = "\t")
# ---- row calibration on held-out negatives (all rows incl. zeros) ----
cal <- rbindlist(lapply(names(NEG), function(P) rbindlist(lapply(names(NEG), function(Q) { d <- a[pop == NEG[[Q]]]
  rbindlist(lapply(c(.90, .95, .99), function(q) data.table(background = P, evaluated_on = Q, mode = fifelse(P == Q, "CV held-out", "cross-population"), level = q,
   frac_rows_above_nominal_1minusq = mean(d[[paste0("nb_", P)]] > q), nominal = 1 - q, frac_rows_with_reads_above = d[n_ext > 0, mean(get(paste0("nb_", P)) > q)],
   frac_rows_outside_training_range = mean(d[[paste0("nbex_", P)]])))) })))); fwrite(cal, file.path(TAB, "B2_T2_row_calibration.tsv"), sep = "\t")
# ---- evaluation ----
gp <- unique(a[, .(gene_ID, pop)]); gs <- a[, .(medF = median(f_main), L = len_ext[1]), by = gene_ID]
gs[, stratum := paste(cut(medF, c(-Inf, 1, 10, 30, 100, Inf), c("<1", "1-10", "10-30", "30-100", ">100")), cut(L, c(0, 30, 60, 150, Inf), c("<=30", "31-60", "61-150", ">150")))]
gp <- merge(gp, gs[, .(gene_ID, stratum)], by = "gene_ID"); cw <- gp[pop == "conserved SCR", .N, by = stratum][, w := N / sum(N)]
sel_of <- function(M, P, q) switch(M, REF = a$ref_S, BG1 = a$ref_S & !is.na(a[[paste0("bg1_", P)]]) & a[[paste0("bg1_", P)]] > q,
  BG2 = a$ref_S & a[[paste0("nb_", P)]] > q, BG3 = a$base3 & a$S & a[[paste0("nb_", P)]] > q)
passv <- function(sel, k) { n <- a[sel, .N, by = gene_ID]; gp[, .(gene_ID, pop, stratum, pass = gene_ID %in% n[N >= k, gene_ID])] }
matched <- function(g, p) { r <- g[pop == p, .(r = mean(pass)), by = stratum]; r <- merge(cw, r, by = "stratum"); sum(r$w * r$r) / sum(r$w) }
sc <- function(sel, k = 2) { g <- passv(sel, k); data.table(conserved = mean(g[pop == "conserved SCR", pass]), ultra_raw = mean(g[pop == NEG[["U"]], pass]), rej_raw = mean(g[pop == NEG[["R"]], pass]),
  ultra_matched = matched(g, NEG[["U"]]), rej_matched = matched(g, NEG[["R"]]), candidates_nonhit = NA_real_) }
qs <- c(seq(.5, .99, by = .01), .995, .999); cur <- list()
for (P in names(NEG)) for (M in c("BG1", "BG2", "BG3")) for (q in qs) cur[[length(cur) + 1]] <- cbind(data.table(background = P, method = M, level = q), sc(sel_of(M, P, q))[, 1:5])
cur <- rbindlist(cur); fwrite(cur, file.path(TAB, "B2_T3_operating_curves.tsv"), sep = "\t")
refr <- rbindlist(lapply(2:5, function(k) cbind(data.table(match_to = paste0("REF >=", k, " libs")), sc(a$ref_S, k)[, 1:5])))
at <- rbindlist(lapply(refr$match_to, function(rn) { tg <- refr[match_to == rn, conserved]
  rbindlist(lapply(c("U", "R"), function(P) rbindlist(lapply(c("BG1", "BG2", "BG3"), function(M) { d <- cur[background == P & method == M][order(level)]; ok <- which(d$conserved >= tg)
    if (!length(ok)) return(data.table(match_to = rn, background = P, method = M, level = NA_real_))
    j <- max(ok); cbind(data.table(match_to = rn, background = P, method = M, level = d$level[j]), d[j, .(conserved, ultra_raw, rej_raw, ultra_matched, rej_matched)]) })))) }))
fwrite(refr, file.path(TAB, "B2_T4_REF_rows.tsv"), sep = "\t"); fwrite(at, file.path(TAB, "B2_T4_methods_at_matched_recovery.tsv"), sep = "\t")
# ---- candidate retention, repeats, strata and support at the setting matched to REF >=3 (background R, primary; U for comparison) ----
ev <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")[, .(gene_ID, tier, screen, validation)]
lev <- at[match_to == "REF >=3 libs", .(background, method, level)]
ret <- list(); rep_ <- list(); stra <- list(); sup <- list()
for (i in seq_len(nrow(lev))) { P <- lev$background[i]; M <- lev$method[i]; q <- lev$level[i]; if (is.na(q)) next; sel <- sel_of(M, P, q); n <- a[sel, .N, by = gene_ID]
  ret[[length(ret) + 1]] <- ev[, .(group = c("2-rep hits", "1-rep hits", "validated", "screen-tested non-hits", "tier-1 genes", "tier-2 genes"), genes = c(sum(screen == "2reps"), sum(screen == "1rep"), sum(validation == "validated"), sum(screen == "0rep"), sum(tier == "T1"), sum(tier == "T2")),
    pass_ge1 = sapply(list(screen == "2reps", screen == "1rep", validation == "validated", screen == "0rep", tier == "T1", tier == "T2"), function(s) sum(s & gene_ID %in% n$gene_ID)),
    pass_ge2 = sapply(list(screen == "2reps", screen == "1rep", validation == "validated", screen == "0rep", tier == "T1", tier == "T2"), function(s) sum(s & gene_ID %in% n[N >= 2, gene_ID])))][, `:=`(background = P, method = M, level = q)]
  rr <- merge(a[sel, .(n = .N, catrep = any(table(category) >= 2)), by = gene_ID], gp, by = "gene_ID")
  rep_[[length(rep_) + 1]] <- rr[, .(genes_ge1 = .N, frac_ge2 = mean(n >= 2), frac_ge3 = mean(n >= 3), frac_category_repeat = mean(catrep)), by = pop][, `:=`(background = P, method = M, level = q)]
  g <- passv(sel, 2); stra[[length(stra) + 1]] <- g[pop %in% c("conserved SCR", NEG), .(genes = .N, pass = mean(pass)), by = .(pop, stratum)][, `:=`(background = P, method = M, level = q)]
  nbx <- if (M %in% c("BG2", "BG3")) paste0("nbex_", P) else NULL
  sup[[length(sup) + 1]] <- a[sel, .(calls = .N, outside_NB_training_range = if (is.null(nbx)) NA_real_ else mean(get(nbx)), thr_extrapolated_band = mean(band_extrap), zero_count_calls = mean(n_ext == 0)), by = pop][, `:=`(background = P, method = M, level = q)] }
ref3 <- passv(a$ref_S, 3); n3 <- a[a$ref_S, .N, by = gene_ID]
ret[[length(ret) + 1]] <- ev[, .(group = c("2-rep hits", "1-rep hits", "validated", "screen-tested non-hits", "tier-1 genes", "tier-2 genes"), genes = c(sum(screen == "2reps"), sum(screen == "1rep"), sum(validation == "validated"), sum(screen == "0rep"), sum(tier == "T1"), sum(tier == "T2")),
  pass_ge1 = sapply(list(screen == "2reps", screen == "1rep", validation == "validated", screen == "0rep", tier == "T1", tier == "T2"), function(s) sum(s & gene_ID %in% n3$gene_ID)),
  pass_ge2 = sapply(list(screen == "2reps", screen == "1rep", validation == "validated", screen == "0rep", tier == "T1", tier == "T2"), function(s) sum(s & gene_ID %in% n3[N >= 3, gene_ID])))][, `:=`(background = "-", method = "REF (>=3 libs; pass_ge2 column = >=3)", level = NA_real_)]
ret <- rbindlist(ret); rep_ <- rbindlist(rep_); stra <- rbindlist(stra); sup <- rbindlist(sup)
fwrite(ret, file.path(TAB, "B2_T5_candidate_retention_at_matched_recovery.tsv"), sep = "\t"); fwrite(rep_, file.path(TAB, "B2_T6_repeated_detection.tsv"), sep = "\t")
fwrite(stra, file.path(TAB, "B2_T7_stratified_detection.tsv"), sep = "\t"); fwrite(sup, file.path(TAB, "B2_T8_support_extrapolation.tsv"), sep = "\t")
