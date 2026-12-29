#!/usr/bin/env Rscript
# RELEASE COPY of workflow/fig3_screen_luciferase/20_luciferase_stats.R (working project). Change: paths are arguments
#   (data folder, stats folder); the analysis code is unchanged (behaviour-preserving refactor).
# Fig. 3H-J - step 20: dual-luciferase statistics (C19). Processing only; plotting is in 30_fig3_panels.R.
# Category: bioRxiv v1 original analysis. Change class: faithful reproduction (port).
# Source logic (read-only): readthrough_insects/R/Readthrough_project/all_luciferase_table_with_raw_values.R
#   l.1906-2350 (panel I: SCR rate bars + one-sided t-tests), l.2354-2475 (J: S2 vs HEK293 correlation),
#   l.2725-2993 (K: Rluc stop/sense ratio, paired Wilcoxon), l.4368-4510 (H: no-insert basal SCR).
# Input : results/fig3_screen_luciferase/data/T12_luciferase.tsv (published Suppl. T12; 409 readings).
#   T12 `SCR_rate_normalised_to_sense` == the script's `rt_rate_norm` (= new_RT_rate):
#   (Fluc/Rluc*1000) / mean sense (CGA|CAG) ratio of the same construct and experiment * 100.
# Port notes:
#   * experiments as in the script: S2 = 8, 9; HEK293 = 4, 5, 6 (6 is not in T12); C2C12 = 2; panel H = all experiments except 2 and 7.
#   * NR ("non-reliable") = Rluc < 90,000 (script constant).
#   * one-sided t-test (alternative "greater"), paired when both groups have n = 3, else Welch unpaired
#     (rstatix::t_test default var.equal = FALSE). Pairing follows T12 row order (UNCERTAIN: the as-run
#     pairing followed the row order of the script's in-memory table, which T12 is assumed to preserve).
#   * stars as rstatix::add_significance: **** < 1e-4, *** < 1e-3, ** < 0.01, * < 0.05, ns.
#   * the script's CG5937 rows are not in T12 (construct dropped from the figure), so its special cases are moot.
# Outputs: results/fig3_screen_luciferase/stats/ panelH_basal.tsv, panelI_values.tsv, panelI_ttests.tsv,
#   panelJ_means.tsv, panelJ_correlation.tsv
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 5_luciferase_statistics.R <data_dir> <stats_dir>")
out  <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

L <- read.delim(file.path(args[1], "T12_luciferase.tsv"), stringsAsFactors = FALSE) %>%
  mutate(row = row_number(),
         symbol_key = toupper(symbol), symbol_key = sub("NACHR\u0391\u0031|NACHR\u03b11", "NACHRALPHA1", symbol_key),
         symbol_key = ifelse(grepl("^NACHR", symbol_key), "NACHRALPHA1", symbol_key),
         stop_codon = toupper(stop_codon), ATG_mutated = toupper(ATG_mutated),
         new_RT_rate = SCR_rate_normalised_to_sense,
         RT_rate = Fluc / Rluc * 1000,
         ND = Rluc < 90000,
         condition = case_when(stop_codon %in% c("CAG", "CGA") ~ "sense",
                               stop_codon != "TAAA" & ATG_mutated == "NO"  ~ "stop",
                               stop_codon != "TAAA" & ATG_mutated == "YES" ~ "stop_ATGmut",
                               stop_codon == "TAAA" & ATG_mutated == "NO"  ~ "TAAA",
                               stop_codon == "TAAA" & ATG_mutated == "YES" ~ "TAAA_ATGmut"))
sel_exp <- function(d) d %>% filter((cells == "S2" & experiment %in% c(8, 9)) |
                                    (cells == "HEK293" & experiment %in% c(4, 5, 6)) |
                                    (cells == "C2C12" & experiment %in% c(2)))
stars <- function(p) cut(p, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf), c("****", "***", "**", "*", "ns"))

# ---- H: basal SCR of the no-insert plasmid, 5 cell lines (experiments != 2, 7) -------------------------------------
H <- L %>% filter(symbol_key == "NO_INSERT", !experiment %in% c(2, 7), RT_rate < 200,   # script l.4377-4379
                     stop_codon %in% c("TGA", "TAG", "TAA"))
wt(H %>% dplyr::select(cells, experiment, stop_codon, Fluc, Rluc, new_RT_rate), "panelH_basal_points.tsv")
wt(H %>% group_by(cells, stop_codon) %>% summarise(n = n(), mean = mean(new_RT_rate), se = sd(new_RT_rate) / sqrt(n()),
                                                   .groups = "drop"), "panelH_basal.tsv")

# ---- I: SCR rate per construct, three cell types; one-sided t-tests ---------------------------------------
gene_order <- c("ADGF-A", "BI", "YEM", "DARK", "CG6282", "NACHRALPHA1", "UNC80", "LCP65AG2", "REB", "CG31140")
I <- sel_exp(L) %>% filter(stop_codon %in% c("TAAA", "TGA", "TAG", "TAA"), symbol_key %in% gene_order) %>%
  mutate(order_group = match(condition, c("stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut")))
wt(I %>% dplyr::select(row, cells, symbol, symbol_key, stop_codon, ATG_mutated, condition, order_group, experiment,
                       Fluc, Rluc, new_RT_rate, ND), "panelI_values.tsv")
comps <- tribble(~group1, ~group2,
                 "stop", "TAAA", "stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut", "stop_ATGmut", "TAAA_ATGmut")
tests <- I %>% distinct(cells, symbol_key) %>% tidyr::crossing(comps) %>% rowwise() %>% do({
  r <- .
  x <- I %>% filter(cells == r$cells, symbol_key == r$symbol_key) %>% arrange(row)
  a <- x$new_RT_rate[x$condition == r$group1]; b <- x$new_RT_rate[x$condition == r$group2]
  if (length(a) >= 2 && length(b) >= 2) {
    paired <- length(a) == 3 && length(b) == 3
    tt <- t.test(a, b, alternative = "greater", paired = paired)
    tibble(cells = r$cells, symbol_key = r$symbol_key, group1 = r$group1, group2 = r$group2, n1 = length(a),
           n2 = length(b), test = ifelse(paired, "paired_t", "welch_t"), statistic = unname(tt$statistic), p = tt$p.value)
  } else tibble()
}) %>% ungroup() %>% mutate(p.signif = as.character(stars(p)))
wt(tests, "panelI_ttests.tsv")

# ---- J: mean SCR rate per construct, S2 vs HEK293 ---------------------------------------------------------
Jm <- L %>% filter((cells == "S2" & experiment %in% c(8, 9)) | (cells == "HEK293" & experiment %in% c(4, 5, 6)),
                   stop_codon %in% c("CGA", "TAAA", "TGA", "TAG", "TAA", "CAG")) %>%
  group_by(cells, symbol_key, condition, stop_codon, ATG_mutated) %>%
  summarise(mean_rt = mean(new_RT_rate), se_rt = sd(new_RT_rate) / sqrt(n()), n = n(), all_nd = all(ND), .groups = "drop")
Jw <- Jm %>% pivot_wider(id_cols = c(symbol_key, condition, stop_codon, ATG_mutated), names_from = cells,
                         values_from = c(mean_rt, se_rt, n, all_nd)) %>%
  filter(condition != "sense", symbol_key %in% c("ADGF-A", "BI", "CG6282", "DARK", "NACHRALPHA1", "UNC80", "YEM")) %>%
  mutate(construct = paste(symbol_key, condition, sep = "_"),
         excluded_in_code = symbol_key == "CG6282" | construct == "DARK_TAAA",               # script: `perfect_correlation`
         excluded_in_legend = construct %in% c("CG6282_stop", "DARK_TAAA"))                  # legend: CG6282 UAG, Dark FS
wt(Jw, "panelJ_means.tsv")
ct <- function(d, set) { k <- cor.test(d$mean_rt_S2, d$mean_rt_HEK293)
  tibble(set = set, n = nrow(d), r = unname(k$estimate), p = k$p.value) }
Jc <- bind_rows(ct(Jw, "all validated constructs"),
                ct(filter(Jw, !excluded_in_code), "excluding all CG6282 + Dark FS (script)"),
                ct(filter(Jw, !excluded_in_legend), "excluding CG6282 UAG + Dark FS (legend wording)"))
wt(Jc, "panelJ_correlation.tsv")

cat("H:\n"); print(as.data.frame(read.delim(file.path(out, "panelH_basal.tsv"))), digits = 3)
cat("I: tests", nrow(tests), "; significant (p<0.05)", sum(tests$p < 0.05), "\n")
cat("J:\n"); print(as.data.frame(Jc), digits = 3)
