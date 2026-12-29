#!/usr/bin/env Rscript
# RELEASE COPY of workflow/fig3_screen_luciferase/11_screen_nbglm_asrun.R (working project). Change: paths are arguments
#   (data folder, stats folder, as-run DGM table for validation); the analysis code is unchanged (behaviour-preserving refactor).
# Fig. 3 - step 11: screen NB-GLM, faithful port of the AS-RUN model (C18).
# Category: bioRxiv v1 original analysis. Change class: faithful reproduction (behaviour-preserving port).
# Source code: original/nb_glm.R (collaborator's `codon_rt_analysis` script; supplied by the user 2026-12-04),
#   which wrote codon_rt_analysis_rep{1,2}.tsv -> combined into codon_rt_analysis_DGM.tsv -> Suppl. T9 statistics.
# Port notes (every deviation is mechanical, none changes the model):
#   * input `raw_counts.tsv` is rebuilt from published T9 (same columns: 8 bin counts, structure_id, species,
#     nt_seq_id, wt_dm6_stop, stop_codon, mutation_pattern, is_control, location);
#   * car::Anova(fit) p for `fraction` (type II LR test) is computed without the `car` package as a likelihood-ratio
#     test of `value ~ species + fraction` vs `value ~ species`, in two forms (both reported, neither tuned):
#       lr_theta_fixed  : reduced model refitted with theta fixed at the full-model estimate
#       lr_theta_refit  : reduced model refitted by glm.nb (theta re-estimated)
#     The form that reproduces the published p-values is reported in screen_asrun_vs_published.tsv.
#   * the supplied nb_glm.R computes log2mfc = log2(mean(per-insert ratios)) only; the as-run output
#     (data/inputs/scr-fig4/input/codon_rt_analysis_DGM.tsv) has a `center` column (mean | median) and T9 publishes
#     the MEDIAN version. Both are computed here (log2mfc, log2mfc_median) and validated against the DGM table.
# Outputs (results/fig3_screen_luciferase/stats/):
#   codon_rt_analysis_asrun.tsv      structure_id, comp, log2mfc, consfc, p (both forms), fdr, rep
#   screen_asrun_vs_published.tsv    per comparison x replicate: n, exact/close matches, max abs differences
#   screen_hits_asrun.tsv            hits (FDR < 0.1 and log2mfc > 0 in both replicates, mediumVSlow2)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(MASS) })

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) stop("usage: Rscript 2_screen_statistics.R <data_dir> <stats_dir> <as-run DGM table or NONE> [published statistics]")
out  <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
T9   <- read.delim(file.path(args[1], "T9_counts.tsv.gz"), stringsAsFactors = FALSE)

count_cols <- c("ultralow01", "Low01", "Medium01", "high01", "ultralow02", "Low02", "Medium02", "high02")
raw <- T9[, c(count_cols, "nt_seq", "structure_id", "species", "nt_seq_id", "wt_dm6_stop", "stop_codon",
              "mutation_pattern", "is_control", "location")]

lr_p <- function(fit, df) {
  ll_full <- as.numeric(logLik(fit))
  red_fixed <- glm(value ~ species, data = df, family = negative.binomial(fit$theta))
  red_refit <- tryCatch(suppressWarnings(glm.nb(value ~ species, data = df)), error = function(e) NULL)
  c(fixed = pchisq(2 * (ll_full - as.numeric(logLik(red_fixed))), df = 1, lower.tail = FALSE),
    refit = if (is.null(red_refit)) NA else
      pchisq(2 * (ll_full - as.numeric(logLik(red_refit))), df = 1, lower.tail = FALSE))
}

run_rep <- function(replicate) {
  tb <- raw
  tb$nt_seq <- NULL
  if (replicate == 1) tb[, 5:8] <- NULL else tb[, 1:4] <- NULL
  colnames(tb)[1:4] <- c("ultra_low", "low", "medium", "high")

  ## Initial filtering (verbatim logic)
  tb <- tb %>%
    arrange(structure_id) %>%
    group_by(structure_id) %>%
    fill(wt_dm6_stop, .direction = "downup") %>%
    filter(stop_codon == wt_dm6_stop) %>%
    filter(n_distinct(species) >= 3 | is_control != "no") %>%
    ungroup() %>%
    filter(mutation_pattern != "pattern_2") %>%
    group_by(nt_seq_id) %>%
    mutate(totalcounts = sum(ultra_low, low, medium, high)) %>%
    ungroup() %>%
    filter(totalcounts > quantile(totalcounts, 0.1)) %>%
    group_by(structure_id) %>%
    filter(n() >= 3 | is_control != "no") %>%
    dplyr::select(-c(wt_dm6_stop, mutation_pattern, totalcounts, stop_codon, location)) %>%
    as.data.frame()

  counts <- cbind(tb[, 1] + tb[, 2], tb[, 3], tb[, 4]); colnames(counts) <- c("low2", "medium", "high")
  tb[, 1:4] <- NULL; tb <- cbind(counts, tb); tb$nt_seq_id <- NULL

  tb.long <- tb %>% filter(is_control == "no") %>% dplyr::select(-c(is_control)) %>%
    pivot_longer(cols = c(low2, medium, high), names_to = "fraction", values_to = "value") %>% as.data.frame()

  frs <- c("high", "medium", "low2")
  res <- c()
  for (fr in frs) {
    res_tmp <- c()
    comp_v <- frs[frs != fr]
    comp <- paste0(comp_v, collapse = "VS")
    for (sid in sort(unique(tb.long$structure_id))) {
      df <- tb.long[tb.long$structure_id == sid & tb.long$fraction != fr, ]
      fit <- tryCatch(suppressWarnings(glm.nb(value ~ species + fraction, data = df)), error = function(e) NA)
      fc <- df[df$fraction == comp_v[1], "value"] / df[df$fraction == comp_v[2], "value"]
      log2mfc <- log2(mean(fc)); consfc <- 1 / (sd(fc) / mean(fc))
      log2mfc_median <- log2(median(fc))   # T9 'log2mfc' = this (the DGM table's center == "median" rows)
      p <- if (length(fit) == 1) c(fixed = NA, refit = NA) else
        tryCatch(suppressWarnings(lr_p(fit, df)), error = function(e) c(fixed = NA, refit = NA))
      res_tmp <- rbind(res_tmp, data.frame(structure_id = sid, comp, log2mfc, log2mfc_median, consfc,
                                           p_theta_fixed = p[["fixed"]], p_theta_refit = p[["refit"]]))
    }
    for (v in c("p_theta_fixed", "p_theta_refit")) {
      x <- res_tmp[[v]]; x[!is.na(x) & x < .Machine$double.eps] <- .Machine$double.eps   # as-run truncation
      res_tmp[[v]] <- x; res_tmp[[sub("^p_", "fdr_", v)]] <- p.adjust(x, "fdr")
    }
    res <- rbind(res, res_tmp)
  }
  res$rep <- replicate
  res
}

asrun <- bind_rows(run_rep(1), run_rep(2))
write.table(asrun, file.path(out, "codon_rt_analysis_asrun.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Compare with published T9 statistics --------------------------------------------------------------------
if (length(args) == 4) {                     # optional check against the published values
published <- read.delim(args[4], stringsAsFactors = FALSE)
pub <- published %>% filter(!is.na(structure_id)) %>% group_by(structure_id) %>%
  summarise(across(matches("^(p|log2mfc|fdr)_rep[12]_(medium|high)VSlow2$"), first), .groups = "drop") %>%
  pivot_longer(-structure_id, names_to = c(".value", "rep", "comp"),
               names_pattern = "^(p|log2mfc|fdr)_rep([12])_(.*)$") %>%
  mutate(rep = as.integer(rep)) %>% filter(!is.na(p) | !is.na(fdr))
cmp <- inner_join(asrun, pub, by = c("structure_id", "rep", "comp"), suffix = c("_asrun", "_pub"))
rel <- function(a, b) abs(a - b) / pmax(abs(b), 1e-300)
summ <- cmp %>% group_by(comp, rep) %>% summarise(
  n_published = n(),
  log2mfc_mean_match_1e6   = sum(rel(log2mfc_asrun, log2mfc_pub) < 1e-6, na.rm = TRUE),
  log2mfc_median_match_1e6 = sum(rel(log2mfc_median, log2mfc_pub) < 1e-6, na.rm = TRUE),
  p_fixed_match_1e6   = sum(rel(p_theta_fixed, p) < 1e-6, na.rm = TRUE),
  p_refit_match_1e6   = sum(rel(p_theta_refit, p) < 1e-6, na.rm = TRUE),
  p_fixed_match_1e2   = sum(rel(p_theta_fixed, p) < 1e-2, na.rm = TRUE),
  p_refit_match_1e2   = sum(rel(p_theta_refit, p) < 1e-2, na.rm = TRUE),
  fdr_fixed_match_1e6 = sum(rel(fdr_theta_fixed, fdr) < 1e-6, na.rm = TRUE),
  fdr_refit_match_1e6 = sum(rel(fdr_theta_refit, fdr) < 1e-6, na.rm = TRUE),
  .groups = "drop")
summ <- bind_rows(summ, tibble(comp = "structures (as-run, any comp)",
  rep = NA, n_published = n_distinct(pub$structure_id), log2mfc_mean_match_1e6 = n_distinct(asrun$structure_id)))
write.table(summ, file.path(out, "screen_asrun_vs_published.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(summ))
}

# ---- Hits (selection rule of the paper: FDR < 0.1 and log2mfc > 0, both replicates, medium vs low2) -----------
hits_for <- function(pcol, comp_name) {
  w <- asrun %>% filter(comp == comp_name) %>%
    dplyr::select(structure_id, rep, log2mfc = log2mfc_median, fdr = all_of(pcol)) %>%
    pivot_wider(names_from = rep, values_from = c(log2mfc, fdr))
  w %>% filter(fdr_1 < 0.1, fdr_2 < 0.1, log2mfc_1 > 0, log2mfc_2 > 0) %>% pull(structure_id)
}
gene <- T9 %>% filter(!is.na(structure_id)) %>% distinct(structure_id, .keep_all = TRUE) %>%
  dplyr::select(structure_id, gene_ID, location)
hits <- bind_rows(lapply(c("fdr_theta_fixed", "fdr_theta_refit"), function(v) bind_rows(
  tibble(structure_id = hits_for(v, "mediumVSlow2"), comp = "mediumVSlow2"),
  tibble(structure_id = hits_for(v, "highVSlow2"),   comp = "highVSlow2")) %>% mutate(p_form = v))) %>%
  left_join(gene, by = "structure_id")
write.table(hits, file.path(out, "screen_hits_asrun.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Validate against the as-run output table (DGM), if present -------------------------------------------------
dgm_file <- args[3]
if (file.exists(dgm_file)) {
  dgm <- read.delim(dgm_file, colClasses = c(structure_id = "character"))
  a2  <- asrun %>% mutate(structure_id = as.character(structure_id))
  j <- inner_join(a2, dgm, by = c("structure_id", "comp", "rep"))
  vd <- j %>% group_by(center, comp, rep) %>% summarise(
    n_dgm = n(),
    log2mfc_match = sum(rel(if_else(center == "median", log2mfc_median, log2mfc.x), log2mfc.y) < 1e-6, na.rm = TRUE),
    consfc_match  = sum(rel(consfc.x, consfc.y) < 1e-6, na.rm = TRUE),
    p_match       = sum(rel(p_theta_fixed, p) < 1e-6, na.rm = TRUE),
    fdr_match     = sum(rel(fdr_theta_fixed, fdr) < 1e-6, na.rm = TRUE),
    p_na_mismatch = sum(is.na(p_theta_fixed) != is.na(p)), .groups = "drop") %>%
    mutate(n_port = sapply(seq_len(n()), function(i) sum(asrun$comp == comp[i] & asrun$rep == rep[i])),
           n_dgm_total = sapply(seq_len(n()), function(i) sum(dgm$center == center[i] & dgm$comp == comp[i] & dgm$rep == rep[i])))
  write.table(vd, file.path(out, "screen_asrun_vs_DGM_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  print(as.data.frame(vd))
}
print(hits %>% count(p_form, comp, name = "structures") %>%
        left_join(hits %>% group_by(p_form, comp) %>% summarise(genes = n_distinct(gene_ID), .groups = "drop"),
                  by = c("p_form", "comp")) %>% as.data.frame())
