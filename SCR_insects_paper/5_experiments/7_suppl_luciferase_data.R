#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l10_luciferase_suppl_data.R (working project). Change: paths are arguments
#   (data folder of script 1, output folder, Fig. 6A wells of script 16); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figures S38, S39, S42, S44, S45, S49 - step 10: dual-luciferase data and statistics (processing only;
# plotting is l20_luciferase_suppl_plots.R).
# Category: bioRxiv v1 original analysis (wet lab; does not depend on the Ribo-seq catalogue version).
# Change class: faithful reproduction (port) of the plotting blocks of
#   readthrough_insects/R/Readthrough_project/all_luciferase_table_with_raw_values.R (read-only; 4510 lines, 2025-11-19):
#     S38        l.1906-2346  "absolute values without sense"  (block B)
#     S39, S42   l.1476-1903  "*_vertical_{Fluc,Rluc}_sense"   (block A)
#     S44        l.2476-2720  scatter S2 vs C2C12, C2C12 vs HEK293
#     S49        l.2725-3400  Rluc stop/sense ratio: A S2-HEK, C/E S2-C2C12, D/F HEK-C2C12, B stop vs FS (3 cell lines)
#     S45        l.4368-4510  no-insert reporter, raw Fluc / Rluc (same rows as Fig. 3H)
# Input: results/fig3_screen_luciferase/data/T12_luciferase.tsv (published Suppl. Table T12, extracted by
#   workflow/fig3_screen_luciferase/00_extract_tables.R; T12 SCR_rate_normalised_to_sense == the script's rt_rate_norm).
# Port notes (differences between the two original blocks are kept, not harmonised):
#   * block A (S39, S42): rows with RT_rate = Fluc/Rluc*1000 < 200; "ND" = Rluc < 300,000; every test UNPAIRED Welch
#     (the script's paired branch is commented to "safer unless you have true matching"), although the legend says
#     "paired when both groups have 3 matched observations".
#   * block B (S38): no RT_rate filter; "ND" = Rluc < 90,000; paired t-test when both groups have n = 3 (pairing by
#     row order; Uncertain, as in Fig. 3I), else Welch.
#   * tests: one-sided t-test, alternative "greater" for group1 > group2 (rstatix::t_test, formula value ~ condition,
#     group1 = first factor level); comparisons stop>FS(TAAA), stop>stop_ATGmut, TAAA>TAAA_ATGmut,
#     stop_ATGmut>TAAA_ATGmut, each only when both groups have >= 2 values. Stars: **** <= 1e-4 ... * <= 0.05.
#   * experiments: S2 = 8, 9; HEK293 = 4, 5, 6 (6 not in T12); C2C12 = 2. S45 = no-insert rows, experiments != 2, 7.
#   * the script's CG5937 special cases are moot (no CG5937 rows in T12).
#   * S49C/D exclude nAChRalpha1 in C2C12 (legend; done outside the saved script, which only drops it in panel B).
# Output: results/suppl_wetlab/luciferase/ (tsv). Usage: Rscript l10_luciferase_suppl_data.R [repo_root]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 7_suppl_luciferase_data.R <data_dir> <out_dir> <panelA_wells.tsv (16_figure_boosting.R)>")
inp  <- file.path(args[1], "T12_luciferase.tsv")
if (!file.exists(inp)) stop("missing ", inp, ": run steps 5.1-5.2b first (run_experiments.sh)")
out  <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

gene_order <- c("ADGF-A", "BI", "YEM", "DARK", "CG6282", "NACHRALPHA1", "UNC80", "LCP65AG2", "REB", "CG31140")
L <- read.delim(inp, stringsAsFactors = FALSE) %>%
  mutate(row = row_number(),
         symbol = toupper(symbol), symbol = ifelse(grepl("^NACHR", symbol), "NACHRALPHA1", symbol),
         stop_codon = toupper(stop_codon), ATG_mutated = toupper(ATG_mutated), cells = toupper(cells),
         new_RT_rate = SCR_rate_normalised_to_sense, RT_rate = Fluc / Rluc * 1000,
         condition = case_when(stop_codon %in% c("CAG", "CGA") ~ "sense",
                               stop_codon %in% c("TGA", "TAA", "TAG") & ATG_mutated == "NO"  ~ "stop",
                               stop_codon %in% c("TGA", "TAA", "TAG") & ATG_mutated == "YES" ~ "stop_ATGmut",
                               stop_codon == "TAAA" & ATG_mutated == "NO"  ~ "TAAA",
                               stop_codon == "TAAA" & ATG_mutated == "YES" ~ "TAAA_ATGmut"),
         construct = paste(symbol, condition, sep = "_"))
exp_of <- list(S2 = c(8, 9), HEK293 = c(4, 5, 6), C2C12 = 2)
in_exp <- function(d, cl) d$cells == cl & d$experiment %in% exp_of[[cl]]
cond_levels <- c("stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut", "sense")
comps <- tribble(~group1, ~group2, "stop", "TAAA", "stop", "stop_ATGmut", "TAAA", "TAAA_ATGmut", "stop_ATGmut", "TAAA_ATGmut")
stars <- function(p) ifelse(is.na(p), NA, ifelse(p <= 1e-4, "****", ifelse(p <= 1e-3, "***", ifelse(p <= 0.01, "**",
                     ifelse(p <= 0.05, "*", "ns")))))

# ---- S38 / S39 / S42: per-construct bars of Fluc and Rluc --------------------------------------------------------
bar_data <- function(cl, block) {
  d <- L[in_exp(L, cl) & L$stop_codon %in% c("CGA", "TAAA", "TGA", "TAG", "TAA", "CAG") & L$symbol %in% gene_order, ]
  if (block == "A") d <- d[d$RT_rate < 200, ]
  if (block == "B") d <- d[d$condition != "sense", ]
  d %>% mutate(ND = Rluc < ifelse(block == "A", 3e5, 9e4), block = block,
               order_group = match(condition, cond_levels)) %>%
    pivot_longer(c(Fluc, Rluc), names_to = "variable", values_to = "value")
}
bar_tests <- function(d, block) {
  d %>% distinct(cells, variable, symbol) %>% tidyr::crossing(comps) %>% rowwise() %>% do({
    r <- .
    x <- d %>% filter(cells == r$cells, variable == r$variable, symbol == r$symbol) %>% arrange(row)
    a <- x$value[x$condition == r$group1]; b <- x$value[x$condition == r$group2]
    if (length(a) >= 2 && length(b) >= 2) {
      paired <- block == "B" && length(a) == 3 && length(b) == 3
      tt <- t.test(a, b, alternative = "greater", paired = paired)
      tibble(cells = r$cells, variable = r$variable, symbol = r$symbol, group1 = r$group1, group2 = r$group2,
             n1 = length(a), n2 = length(b), test = ifelse(paired, "paired_t", "welch_t"),
             statistic = unname(tt$statistic), p = tt$p.value)
    } else tibble()
  }) %>% ungroup() %>% mutate(p.signif = stars(p), block = block)
}
figs <- list(S38 = list(block = "B", cells = c("S2", "HEK293")),
             S39 = list(block = "A", cells = c("S2", "HEK293")),
             S42 = list(block = "A", cells = "C2C12"))
for (f in names(figs)) {
  d <- bind_rows(lapply(figs[[f]]$cells, bar_data, block = figs[[f]]$block))
  wt(d %>% select(row, cells, experiment, symbol, stop_codon, ATG_mutated, condition, order_group, variable, value, ND),
     paste0(f, "_values.tsv"))
  wt(bar_tests(d, figs[[f]]$block), paste0(f, "_ttests.tsv"))
}

# ---- S44: mean SCR rate per construct, pairs of cell lines --------------------------------------------------------
keep7 <- c("ADGF-A", "BI", "CG6282", "DARK", "NACHRALPHA1", "UNC80", "YEM")
rate_wide <- function(c1, c2) {
  L[in_exp(L, c1) | in_exp(L, c2), ] %>%
    filter(stop_codon %in% c("CGA", "TAAA", "TGA", "TAG", "TAA", "CAG")) %>%
    group_by(cells, symbol, condition, construct, stop_codon, ATG_mutated) %>%
    summarise(mean_rt = mean(new_RT_rate), se_rt = sd(new_RT_rate) / sqrt(n()), .groups = "drop") %>%
    pivot_wider(names_from = cells, values_from = c(mean_rt, se_rt)) %>%
    filter(condition != "sense", symbol %in% keep7) %>%
    mutate(in_fit = symbol %in% c("ADGF-A", "BI", "NACHRALPHA1", "UNC80", "YEM") |
                    (symbol == "DARK" & construct != "DARK_TAAA"))          # script: `perfect_correlation`
}
cor_row <- function(x, y, set, pair) { k <- cor.test(x, y)
  tibble(pair = pair, set = set, n = length(x), r = unname(k$estimate), p = k$p.value) }
s30 <- list(S2_C2C12 = rate_wide("S2", "C2C12"), C2C12_HEK293 = rate_wide("C2C12", "HEK293"))
for (k in names(s30)) wt(s30[[k]], paste0("S44_", k, "_means.tsv"))
a <- s30$S2_C2C12; b <- s30$C2C12_HEK293
wt(bind_rows(
  cor_row(a$mean_rt_S2, a$mean_rt_C2C12, "all", "S2 vs C2C12"),
  cor_row(a$mean_rt_S2[a$in_fit], a$mean_rt_C2C12[a$in_fit], "excl. all CG6282 + Dark FS (script)", "S2 vs C2C12"),
  cor_row(b$mean_rt_C2C12, b$mean_rt_HEK293, "all", "C2C12 vs HEK293"),
  cor_row(b$mean_rt_C2C12[b$in_fit], b$mean_rt_HEK293[b$in_fit], "excl. all CG6282 + Dark FS (script)", "C2C12 vs HEK293")),
  "S44_correlations.tsv")

# ---- S49: Rluc (upstream of the stop) of stop / FS constructs normalised to the sense construct --------------------
R <- L[in_exp(L, "S2") | in_exp(L, "HEK293") | in_exp(L, "C2C12"), ] %>%
  filter(stop_codon %in% c("CGA", "TAAA", "TGA", "TAG", "TAA", "CAG"))
sense <- R %>% filter(condition == "sense") %>% group_by(cells, symbol) %>% summarise(mean_rluc_sense = mean(Rluc), .groups = "drop")
ratio <- R %>% filter(stop_codon %in% c("TGA", "TAG", "TAA", "TAAA")) %>% left_join(sense, by = c("cells", "symbol")) %>%
  group_by(cells, symbol, condition, construct, stop_codon, ATG_mutated) %>%
  summarise(ratio = mean(Rluc) / first(mean_rluc_sense), mean_rt = mean(new_RT_rate), n = n(), .groups = "drop") %>%
  filter(is.finite(ratio)) %>% mutate(cat = factor(ifelse(stop_codon == "TAAA", "FS", "stop"), c("stop", "FS")))
wt(ratio, "S49_ratios_long.tsv")
rw <- ratio %>% select(cells, symbol, condition, construct, stop_codon, ATG_mutated, ratio) %>%
  pivot_wider(names_from = cells, values_from = ratio)
wt(rw, "S49_ratios_wide.tsv")
ok <- function(x, y) is.finite(x) & is.finite(y)
nach <- rw$symbol == "NACHRALPHA1"
s37c <- list(A = c("S2", "HEK293", FALSE), C = c("S2", "C2C12", TRUE), D = c("HEK293", "C2C12", TRUE),
             E = c("S2", "C2C12", FALSE), F = c("HEK293", "C2C12", FALSE))
wt(bind_rows(lapply(names(s37c), function(p) { s <- s37c[[p]]; x <- rw[[s[1]]]; y <- rw[[s[2]]]
  k <- ok(x, y) & !(as.logical(s[3]) & nach)
  cor_row(x[k], y[k], ifelse(as.logical(s[3]), "excl. nAChRalpha1", "all"), paste0("panel ", p, ": ", s[1], " vs ", s[2]))
})), "S49_correlations.tsv")
# panel B (S57, user 2026-12-23): three cell lines, tested as Fig. 6A. Wells / mean sense Rluc; per experiment, wells of a
# variant are averaged on log2 and stop is compared with FS; experiments lacking either are dropped; contrasts are averaged
# per construct pair (symbol x ATG_mutated); paired Wilcoxon signed-rank test on one value per pair. HEK293 / S2 wells are
# those of Fig. 6A (panelA_wells.tsv); C2C12 (one experiment, not in Fig. 6A) excludes nAChRalpha1, as before.
w6 <- read.delim(args[3]) %>%
  transmute(cells, symbol = g, ATG_mutated = sub(".* ", "", condition_pair), stop_codon, cat, experiment, ratio)
wc <- R %>% filter(cells == "C2C12", !symbol %in% c("NO_INSERT", "NACHRALPHA1"), stop_codon %in% c("TGA", "TAG", "TAA", "TAAA")) %>%
  inner_join(sense, by = c("cells", "symbol")) %>%
  transmute(cells, symbol, ATG_mutated, stop_codon, cat = ifelse(stop_codon == "TAAA", "FS", "stop"), experiment, ratio = Rluc / mean_rluc_sense)
wells <- bind_rows(w6, wc)
wt(wells, "S49B_wells.tsv")
ex <- wells %>% group_by(cells, symbol, ATG_mutated, experiment, cat) %>% summarise(v = mean(log2(ratio)), .groups = "drop")
pairs <- ex %>% filter(symbol != "NO_INSERT") %>% group_by(cells, symbol, ATG_mutated, experiment) %>% filter(n() == 2) %>%
  group_by(cells, symbol, ATG_mutated, cat) %>% summarise(v = mean(v), .groups = "drop") %>% pivot_wider(names_from = cat, values_from = v) %>%
  transmute(cells, symbol, ATG_mutated, stop = 2^stop, FS = 2^FS)
wt(pairs, "S49B_pairs.tsv")
wt(wells %>% filter(symbol == "NO_INSERT") %>% group_by(cells, stop_codon) %>% summarise(ratio = 2^mean(log2(ratio)), .groups = "drop"),
   "S49B_noinsert.tsv")
wt(pairs %>% group_by(cells) %>% summarise(n_pairs = n(), n_stop_higher = sum(stop > FS), median_stop_over_FS = 2^median(log2(stop / FS)),
   p = wilcox.test(log2(stop) - log2(FS), exact = TRUE)$p.value, .groups = "drop"), "S49B_wilcoxon.tsv")

# ---- S45: no-insert reporter (basal termination), raw Fluc / Rluc -------------------------------------------------
s31 <- L %>% filter(symbol == "NO_INSERT", RT_rate < 200, !experiment %in% c(2, 7), stop_codon %in% c("TGA", "TAG", "TAA")) %>%
  select(cells, experiment, stop_codon, Fluc, Rluc) %>% pivot_longer(c(Fluc, Rluc), names_to = "variable", values_to = "value")
wt(s31, "S45_values.tsv")
wt(s31 %>% group_by(variable, cells, stop_codon) %>%
     summarise(n = n(), mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop"), "S45_summary.tsv")

cat("S44:\n"); print(as.data.frame(read.delim(file.path(out, "S44_correlations.tsv"))), digits = 3)
cat("S49:\n"); print(as.data.frame(read.delim(file.path(out, "S49_correlations.tsv"))), digits = 3)
print(as.data.frame(read.delim(file.path(out, "S49B_wilcoxon.tsv"))), digits = 3)
for (f in names(figs)) { t <- read.delim(file.path(out, paste0(f, "_ttests.tsv")))
  cat(f, ": tests", nrow(t), "; p<0.05:", sum(t$p < 0.05), "\n") }
