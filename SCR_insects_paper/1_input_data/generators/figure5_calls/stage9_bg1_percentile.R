#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage9_background_adjusted_calls/stage9_bg1_percentile.R; changed: file paths, and left out: the evaluation after the scores. Run by run.sh (from <out>/work).
# Stage 9 (EXPLORATORY), BG1 only: REF call AND extension signal above an empirical background percentile (90/95/99 %).
# Background = negative-population rows INCLUDING zero counts, stratified by library x CDS-density bin x extension-length bin (fallbacks:
# sample category, then pooled when a cell has < MINC rows). Signal = RT_rate (extension density relative to CDS; depth-normalised by construction).
# Gene-level 5-fold CV within each negative population; the other negative population and all non-training genes are scored with a full fit
# (cross-population test). Input: cached table chain/s9tmp/a.rds (assembled by stage9_background_calls.R; not reassembled here). No NB models.
# Run: R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/stage9_bg1_percentile.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
set.seed(20261209); OUT <- "chain/fig5_stage9_background_adjusted_calls"; TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures"); MINC <- 30
a <- readRDS("chain/s9tmp/a.rds"); NEG <- c(U = "ultrastop pseudo-extension", R = "classifier-rejected")
mx <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")
a[, `:=`(fbin = cut(f_main, c(-Inf, 1, 10, 30, 100, Inf), c("<1", "1-10", "10-30", "30-100", ">100")), lbin = cut(len_ext, c(0, 30, 60, 150, Inf), c("<=30", "31-60", "61-150", ">150")))]
a[, cell1 := paste(lib, fbin, lbin)]; a[, cell2 := paste(category, fbin, lbin)]; a[, cell3 := paste(fbin, lbin)]
# empirical percentile of x within a sorted background vector, vectorised per cell: rank by merging background and observations in one sort
pct_in_cell <- function(tr, ev, cell) {          # fraction of background values < observation (strict), one findInterval over composite keys
  vmax <- max(c(tr$RT_rate, ev$RT_rate), na.rm = TRUE) * 1.001
  cid <- factor(c(tr[[cell]], ev[[cell]])); ci <- as.integer(cid); ntr <- nrow(tr)
  kb <- ci[seq_len(ntr)] + tr$RT_rate / vmax; ko <- ci[-seq_len(ntr)] + ev$RT_rate / vmax    # key = cell id + scaled signal in [0, 1)
  ob <- sort(kb); nc <- tabulate(ci[seq_len(ntr)], nlevels(cid)); start <- c(0L, cumsum(nc))[ci[-seq_len(ntr)]]
  cnt <- findInterval(ko, ob, left.open = TRUE) - start; n <- nc[ci[-seq_len(ntr)]]
  data.table(p = fifelse(n > 0, cnt / n, NA_real_), n = n) }
bg1 <- function(tr, ev) {
  r <- vector("list", 3); for (L in 1:3) r[[L]] <- pct_in_cell(tr, ev, paste0("cell", L))
  use <- fifelse(!is.na(r[[1]]$n) & r[[1]]$n >= MINC, 1L, fifelse(!is.na(r[[2]]$n) & r[[2]]$n >= MINC, 2L, 3L))
  p <- fifelse(use == 1L, r[[1]]$p, fifelse(use == 2L, r[[2]]$p, r[[3]]$p));   n <- fifelse(use == 1L, r[[1]]$n, fifelse(use == 2L, r[[2]]$n, r[[3]]$n)); list(p = p, level = use, n = n) }
for (P in names(NEG)) {
  pn <- NEG[[P]]; sc <- rep(NA_real_, nrow(a)); lv <- rep(NA_integer_, nrow(a)); nn <- rep(NA_integer_, nrow(a))
  own <- which(a$pop == pn); gl <- unique(a$gene_ID[own]); fo <- setNames(sample(rep(1:5, length.out = length(gl))), gl); ff <- fo[a$gene_ID[own]]
  for (k in 1:5) { r <- bg1(a[own[ff != k]], a[own[ff == k]]); sc[own[ff == k]] <- r$p; lv[own[ff == k]] <- r$level; nn[own[ff == k]] <- r$n }
  oth <- setdiff(seq_len(nrow(a)), own); r <- bg1(a[own], a[oth]); sc[oth] <- r$p; lv[oth] <- r$level; nn[oth] <- r$n
  set(a, j = paste0("bg1_", P), value = sc); set(a, j = paste0("lvl_", P), value = lv); set(a, j = paste0("nbg_", P), value = nn); cat("BG1 background", P, "done\n") }
a[, `:=`(ref_S = call & S)]
# ---- row-level calibration on held-out negatives (all rows incl. zeros) ----
