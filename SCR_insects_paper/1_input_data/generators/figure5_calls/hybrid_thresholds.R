# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage15_length_GAM_uniform_filter/hybrid_thresholds.R; changed: file paths. Run by run.sh (from <out>/work).
# Hybrid coverage / drop-off thresholds (DECISIONS S35, user decision 2026-12-11). Sourced by stage15b_calls.R and stage19.R after
# load(gam_functions.RData). Uses the existing fitted models (same weighted quantile regressions; nothing is refitted or tuned).
#   * extension FPKM below the fitted range, within it: as before (FPKM clamped to sup$E; inside the range this is the fitted model)
#   * extension FPKM above the fitted range (sup$E[2], the 99th percentile of the reference observations): the fitted log-linear spline is
#     continued (natural splines are linear beyond the boundary knot); never less strict than the boundary value (max / min guards)
#   * extension length: always clamped to sup$L
# Bounds by construction: coverage minimum = min(exp(.), 1) in (0, 1]; drop-off maximum = max(exp(.) - 0.001, 0), > 0 while exp(.) > 0.001
# (reached only beyond ~7e5 FPKM; observed maximum 9,074). The guards never bind for the accepted coefficients (additive log-scale model,
# boundary slopes +0.55 for coverage and -0.68 for drop-off per ln FPKM); they are kept as explicit safeguards.
thr_hybrid <- function(new) {
  cl <- direct(f, new, "add")                                   # clamped thresholds (the previous rule, DECISIONS S29/S30)
  cov <- cl$cov; drop <- cl$drop; up <- which(!is.na(new$expression) & new$expression > sup$E[2])
  if (length(up)) {
    w <- gw(f$gene_ID); X <- design(f, "add")
    bc <- qrfit(X, fwd$cov(f$cov), w, TAU["cov"]); bd <- qrfit(X, fwd$drop(f$drop), w, TAU["drop"])   # identical to the fits inside direct()
    Z <- unname(cbind(1, bs_(log(new$expression[up]), 3, rE, sup$E), bs_(xL(new$length[up]), 3, rL, sup$L)))
    cov[up] <- pmax(inv$cov(drop(Z %*% bc)), cl$cov[up]); drop[up] <- pmin(inv$drop(drop(Z %*% bd)), cl$drop[up]) }
  list(cov = cov, drop = drop, cov_clamp = cl$cov, drop_clamp = cl$drop) }
