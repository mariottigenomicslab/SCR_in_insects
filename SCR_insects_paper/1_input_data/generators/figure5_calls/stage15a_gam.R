#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage15_length_GAM_uniform_filter/stage15a_gam.R; changed: file paths. Run by run.sh (from <out>/work).
# Stage 15a (EXPLORATORY, category 3): coverage / drop-off thresholds as functions of extension FPKM and extension length.
# Reference set = that of the original GAM (conserved SCR observations with the position criteria, ext FPKM >= 0.1, RT rate < 2, score >= 9).
# Compares by gene-grouped 10-fold CV (pinball loss): original decile GAM, binned 2D GAM, direct quantile regression (expr; additive; interaction).
suppressPackageStartupMessages({ library(data.table); library(mgcv); library(splines) })
OUT <- "chain/fig5_stage15_length_GAM_uniform_filter"; wr <- function(x, f) fwrite(x, file.path(OUT, "tables", f), sep = "\t")
o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds"); d <- as.data.table(o$df_calls)
sc <- fread("inputs/tables/c06_scoring/scored_candidates_T3.tsv", select = c("transcript_id", "final_score"))
f <- d[expression >= 0.1 & RT_rate < 2 & first_quartile_of_the_length >= index_of_first_nonzero & index_of_last_nonzero >= last_quartile_of_the_length & jungreis_detected == TRUE &
       transcript_id %in% sc[final_score >= 9, transcript_id], .(gene_ID, expression, length, cov = percentage_of_non_zero_bp, drop = drop_off)]
stopifnot(!anyNA(f))
# ---- original method ----
orig_fit <- function(tr) { b <- cut(tr$expression, breaks = quantile(tr$expression, seq(0, 1, .1)), include.lowest = TRUE)
  band <- tr[, .(expr_mid = median(expression), cov = quantile(cov, .05), drop = quantile(drop, .95), n = .N), by = .(b)][n >= 5]
  list(cov = gam(cov ~ s(expr_mid, k = 6), data = band), drop = gam(drop ~ s(expr_mid, k = 6), data = band)) }
orig_pred <- function(m, new) lapply(m, function(z) as.numeric(predict(z, list(expr_mid = new$expression))))
m0 <- orig_fit(f); chk <- orig_pred(m0, d)
stopifnot(max(abs(chk$cov - d$percetagemin_learned)) < 1e-6, max(abs(chk$drop - d$RT_dropoff_max)) < 1e-6)   # original thresholds reproduced
# ---- predictor support: lengths = 2.5-97.5 % of reference GENES; expression = 1-99 % of reference observations ----
gl <- f[, .(L = length[1]), by = gene_ID]; sup <- list(E = unname(quantile(f$expression, c(.01, .99))), L = unname(quantile(gl$L, c(.025, .975), type = 1)))
xE <- function(v) log(pmin(pmax(v, sup$E[1]), sup$E[2])); xL <- function(v) log(pmin(pmax(v, sup$L[1]), sup$L[2]))
kn <- function(x, df) quantile(x, seq(0, 1, length.out = df + 1))[2:df]
bs_ <- function(x, df, ref, bk) ns(x, knots = kn(ref, df), Boundary.knots = log(bk))
rE <- xE(f$expression); rL <- xL(f$length)
design <- function(new, form) { E <- xE(new$expression); L <- xL(new$length); X <- cbind(1, bs_(E, 3, rE, sup$E))
  if (form %in% c("add", "int")) X <- cbind(X, bs_(L, 3, rL, sup$L))
  if (form == "int") { a <- bs_(E, 2, rE, sup$E); b <- bs_(L, 2, rL, sup$L); X <- cbind(X, a[, 1] * b, a[, 2] * b) }
  unname(X) }
# ---- quantile regression by MM iterations (Hunter & Lange 2000), on the log scale (quantiles are transformation-equivariant) ----
qrfit <- function(X, y, w, tau) { b <- lm.wfit(X, y, w)$coefficients
  for (eps in c(1e-2, 1e-3, 1e-4, 1e-5, 1e-6)) for (i in 1:300) { a <- w / (eps + abs(y - drop(X %*% b)))
      bn <- solve(crossprod(X * a, X), crossprod(X, a * y + (2 * tau - 1) * w)); done <- max(abs(bn - b)) < 1e-7; b <- bn; if (done) break }
  drop(b) }
EPS <- 0.001; fwd <- list(cov = function(v) log(v), drop = function(v) log(v + EPS)); inv <- list(cov = function(v) pmin(exp(v), 1), drop = function(v) pmax(exp(v) - EPS, 0))
TAU <- c(cov = 0.05, drop = 0.95)
gw <- function(g) { n <- ave(rep(1, length(g)), g, FUN = sum); w <- 1 / n; w / mean(w) }
direct <- function(tr, new, form, weight = "gene") { w <- if (weight == "gene") gw(tr$gene_ID) else rep(1, nrow(tr))
  sapply(c("cov", "drop"), function(v) inv[[v]](drop(design(new, form) %*% qrfit(design(tr, form), fwd[[v]](tr[[v]]), w, TAU[v]))), simplify = FALSE) }
binned <- function(tr, new) { cutq <- function(v) cut(v, quantile(v, seq(0, 1, .2)), include.lowest = TRUE)
  b <- copy(tr)[, `:=`(e = cutq(expression), l = cutq(length))][, .(E = log(median(expression)), L = log(median(length)), cov = quantile(cov, .05), drop = quantile(drop, .95), n = .N), by = .(e, l)][n >= 10]
  nd <- data.frame(E = xE(new$expression), L = xL(new$length))
  sapply(c("cov", "drop"), function(v) inv[[v]](as.numeric(predict(gam(as.formula("y ~ s(E, k=4) + s(L, k=4)"), data = cbind(b, y = fwd[[v]](b[[v]])), weights = n / mean(n)), nd))), simplify = FALSE) }
# solver check: intercept-only fit equals the sample quantile
stopifnot(abs(qrfit(matrix(1, nrow(f), 1), log(f$cov), rep(1, nrow(f)), .05) - quantile(log(f$cov), .05)) < 0.02)
# ---- gene-grouped 10-fold CV, 5 repeats ----
METH <- c("orig_decile", "binned_2D", "QR_expr", "QR_additive", "QR_interaction", "QR_additive_obsweight")
genes <- unique(f$gene_ID); set.seed(15)
cv <- rbindlist(lapply(1:5, function(rp) { fold <- setNames(sample(rep(1:10, length.out = length(genes))), genes)[f$gene_ID]
  rbindlist(lapply(1:10, function(k) { tr <- f[fold != k]; te <- f[fold == k]
    pr <- list(orig_decile = orig_pred(orig_fit(tr), te), binned_2D = binned(tr, te), QR_expr = direct(tr, te, "expr"), QR_additive = direct(tr, te, "add"),
               QR_interaction = direct(tr, te, "int"), QR_additive_obsweight = direct(tr, te, "add", "obs"))
    rbindlist(lapply(METH, function(m) rbindlist(lapply(c("cov", "drop"), function(v) { q <- pr[[m]][[v]]; u <- te[[v]] - q
      te[, .(rep = rp, method = m, metric = v, gene_ID, expression, length, pred = q, loss = u * (TAU[v] - (u < 0)), outside = if (v == "cov") u < 0 else u > 0)] })))) })) }))
gene_l <- cv[, .(loss = mean(loss)), by = .(method, metric, gene_ID)]
cmp <- function(a, b) rbindlist(lapply(c("cov", "drop"), function(v) { x <- merge(gene_l[method == a & metric == v], gene_l[method == b & metric == v], by = "gene_ID"); di <- x$loss.x - x$loss.y
  data.table(metric = v, model = a, versus = b, loss_diff = mean(di), se = sd(di) / sqrt(length(di)), rel_diff_pct = 100 * mean(di) / mean(x$loss.y)) }))
wr(rbind(cmp("binned_2D", "orig_decile"), cmp("QR_expr", "orig_decile"), cmp("QR_additive", "orig_decile"), cmp("QR_additive", "QR_expr"), cmp("QR_additive", "binned_2D"),
         cmp("QR_interaction", "QR_additive"), cmp("QR_additive_obsweight", "QR_additive")), "G1_cv_paired_loss.tsv")
wr(cv[, .(loss_gene_balanced = NA_real_, loss_obs = mean(loss), frac_outside_obs = mean(outside)), by = .(method, metric)][, loss_gene_balanced := NULL][
     merge(gene_l[, .(loss_gene = mean(loss)), by = .(method, metric)], cv[, .(r = mean(outside)), by = .(method, metric, gene_ID)][, .(frac_outside_gene = mean(r)), by = .(method, metric)]), on = c("method", "metric")], "G2_cv_summary.tsv")
Lb <- c(0, 60, 150, 450, 900, Inf); Eb <- c(0, 2, 5, 10, 30, Inf)
cal <- rbind(cv[, .(by = "length_nt", bin = cut(length, Lb), method, metric, gene_ID, outside)], cv[, .(by = "ext_FPKM", bin = cut(expression, Eb), method, metric, gene_ID, outside)])
wr(cal[, .(obs = .N / 5, genes = uniqueN(gene_ID), frac_outside = round(mean(outside), 4)), by = .(by, bin, method, metric)][order(by, metric, method, bin)], "G3_calibration_by_length_expression.tsv")
# ---- final fits on all reference observations ----
saveRDS(list(f = f, sup = sup), file.path(OUT, "tables/gam_reference.rds"))
predict_all <- function(new, form = "add", weight = "gene") direct(f, new, form, weight)
grid <- CJ(expression = c(0.2, 1, 3, 10, 30, 100), length = c(30, 60, 150, 300, 450, 900, 1500))
op <- orig_pred(m0, grid); ap <- predict_all(grid); ob <- predict_all(grid, weight = "obs")
wr(cbind(grid, cov_min_orig = op$cov, cov_min_new = ap$cov, cov_min_new_obsw = ob$cov, drop_max_orig = op$drop, drop_max_new = ap$drop, drop_max_new_obsw = ob$drop), "G4_threshold_grid.tsv")
wr(data.table(predictor = c("extension FPKM", "extension length nt"), low = c(sup$E[1], sup$L[1]), high = c(sup$E[2], sup$L[2]), ref_obs = nrow(f), ref_genes = uniqueN(f$gene_ID)), "G0_support.tsv")
for (x in c("G0_support", "G1_cv_paired_loss", "G2_cv_summary", "G4_threshold_grid")) { cat("\n==", x, "\n"); print(fread(file.path(OUT, "tables", paste0(x, ".tsv"))), nrows = 60, digits = 3) }
cat("\n== calibration (length)\n"); print(dcast(fread(file.path(OUT, "tables/G3_calibration_by_length_expression.tsv"))[by == "length_nt"], metric + method ~ bin, value.var = "frac_outside"))
cat("\n== calibration (expr)\n"); print(dcast(fread(file.path(OUT, "tables/G3_calibration_by_length_expression.tsv"))[by == "ext_FPKM"], metric + method ~ bin, value.var = "frac_outside"))
save(f, sup, m0, orig_fit, orig_pred, direct, design, qrfit, xE, xL, kn, bs_, rE, rL, fwd, inv, TAU, gw, EPS, file = file.path(OUT, "tables/gam_functions.RData"))
