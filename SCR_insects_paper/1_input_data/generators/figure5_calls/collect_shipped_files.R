#!/usr/bin/env Rscript
# Last step: the files of 1_input_data/computed/figure5_calls.tar.gz, from the tables of the chain.
#   collect_shipped_files.R calls       <out>  stage 15 tables, the Figure 5 gene list (as workflow/figures/fig5/fig5_two_block/0_collect_data.sh)
#                                              and S46_points.tsv.gz (data part of 4_S41_thresholds.R in the same folder of the working project)
#   collect_shipped_files.R background  <out>  background_per_cluster.tsv from the stage 19 tables (data part of the working project's
#                                              workflow/figures/suppl/s_fig5_background_page.R; both reference sets are kept)
suppressMessages({ library(data.table); library(splines) })
a <- commandArgs(TRUE); stopifnot(length(a) == 2, a[1] %in% c("calls", "background")); out <- a[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (a[1] == "calls") {
  S15 <- "chain/fig5_stage15_length_GAM_uniform_filter/tables"
  F <- c("gam_reference.rds", "gene_metadata.tsv", "sample_metadata.tsv", "state_codes.tsv", paste0("matrix_", c("state_lenGAM", "canonical_FPKM", "extension_FPKM", "expected_reads"), ".tsv.gz"))
  stopifnot(file.copy(file.path(S15, F), out), file.copy(file.path(S15, "D_T12_genes.tsv"), file.path(out, "genes_fig5.tsv")))
  # ---- S46_points: every gene x sample with extension FPKM >= 0.1; used_for_fit = the reference observations that fitted the thresholds ----
  load(file.path(S15, "gam_functions.RData"))   # f = the reference observations
  L <- fread(file.path(S15, "long_gene_library.tsv.gz")); gm <- fread(file.path(S15, "gene_metadata.tsv"))
  pts <- merge(L[ext_FPKM >= 0.1, .(gene_ID, library, expression = ext_FPKM, length = ext_length, cov = coverage, drop = drop_off, pass = state_new >= 4)],
               gm[, .(gene_ID, conserved)], by = "gene_ID"); stopifnot(!anyNA(pts$cov), !anyNA(pts$drop))
  o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds"); dc <- as.data.table(o$df_calls)
  sc <- fread("inputs/tables/c06_scoring/scored_candidates_T3.tsv", select = c("transcript_id", "final_score"))
  fk <- dc[expression >= 0.1 & RT_rate < 2 & first_quartile_of_the_length >= index_of_first_nonzero & index_of_last_nonzero >= last_quartile_of_the_length & jungreis_detected == TRUE &
           transcript_id %in% sc[final_score >= 9, transcript_id], paste(gene_ID, Custom.file.name)]
  stopifnot(length(fk) == nrow(f), sum(abs(sort(dc[paste(gene_ID, Custom.file.name) %in% fk, expression]) - sort(f$expression))) < 1e-6)
  pts[, fit := paste(gene_ID, library) %in% fk]; stopifnot(sum(pts$fit) == nrow(f))
  pts[, cls := fifelse(conserved & pass, 1L, fifelse(conserved, 2L, fifelse(pass, 3L, 4L)))]; setorder(pts, -cls)   # drawing order of the figure = row order of the file
  fwrite(pts[, .(gene_ID, library, expression, length, cov, drop, conserved, passed = pass, used_for_fit = fit)], file.path(out, "S46_points.tsv.gz"), sep = "\t")
  cat("points", nrow(pts), "| reference observations", nrow(f), "\n")
} else {
  IN <- "chain/fig5_stage19_background_reliability/tables"
  s <- fread(file.path(IN, "SUMMARY_per_cluster.tsv")); b <- fread(file.path(IN, "B_call_level_background.tsv"))[cells_set == "all expressed"]; n <- fread(file.path(IN, "C_negative_cluster_summary.tsv"))
  d <- merge(b[, .(cluster, reference, observed_all, observed_supported = observed, background_pct = pct_of_observed, lo = pct_lo, hi = pct_hi)], n[, .(cluster, reference, negative_genes = assigned, negative_share_pct = 100 * share_of_passing)], by = c("cluster", "reference"))
  d <- merge(d, s[, .(cluster, block, genes, conserved_pct, validated)], by = "cluster")
  d[, fig5_share_pct := 100 * genes / sum(genes), by = reference]
  fwrite(d, file.path(out, "background_per_cluster.tsv"), sep = "\t") }
