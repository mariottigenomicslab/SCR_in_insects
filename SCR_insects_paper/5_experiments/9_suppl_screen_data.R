#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l30_screen_suppl_data.R (working project). Change: paths are arguments
#   (data folder of script 1, gene symbols, confidence icons, output folder); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figures S35, S36, S40, S41 - step 30: pooled-screen data (processing only; plots: l40_screen_suppl_plots.R).
# Category: bioRxiv v1 original analysis (C18 screen; independent of the Ribo-seq catalogue version).
# Change class: RECONSTRUCTION from the figure legends + published Suppl. Table T9. The original plotting code was not
#   found (searched the authors' script folders, 2026-12-04; probably the
#   screen collaborator's). Conventions shared with workflow/fig3_screen_luciferase/12_screen_panel_data.R (read only):
#   symbol map, hit rule, control groups, log10(CPM + 1).
# Input: results/fig3_screen_luciferase/data/T9_screen.tsv.gz (9,937 inserts), 1_input_data/metadata/screen_gene_symbols.tsv,
#   config/suppl_wetlab/s27_s28_confidence.tsv (panel list + transcribed confidence symbols).
# Definitions:
#   S35A  T9 logFC_<fraction>_rep1 vs _rep2 (enrichment over unsorted cells); Pearson per group: all inserts,
#         controls (is_control negative = frameshift n = 11, positive = sense n = 6), bona fide = structures 1119, 1195,
#         1157 (around-stop Dark, mIF3, tadr) + 104 (tadr CDS_UTR); n = 21 (user-confirmed; see l35). Published n = 10,052 inserts (T9: 9,937; OQ16).
#   S35B  log10(CPM) unsorted rep1 vs rep2;  S35C  unsorted rep1 vs plasmid (Pearson on log10 CPM, CPM > 0).
#   S36   stop codon = nt_seq[current_stop_codon_index + 1 .. + 3] (0-based index; checked below); logos of -6..-1 and
#         +4..+9. Library = all non-control inserts; hits = all inserts of the 27 hit structures (T9 rule: FDR < 0.1 and
#         log2mfc > 0, mediumVSlow2, both replicates).
#   S40/S41 one around-stop structure per gene (config); per stop codon of the insert: log10(CPM + 1) per insert, fraction
#         and replicate; label log2FC = log2[ median(CPM_medium + 1) / median(CPM_ultralow,low + 1) ] over all inserts and
#         both replicates (reproduces the 6 published labels of Dark and mIF3 exactly; checked for all panels below).
# Output: results/suppl_wetlab/screen/*.tsv. Usage: Rscript l30_screen_suppl_data.R [repo_root]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: Rscript 9_suppl_screen_data.R <data_dir> <gene_symbols> <s27_s28_confidence.tsv> <out_dir>")
inp  <- file.path(args[1], "T9_screen.tsv.gz")
if (!file.exists(inp)) stop("missing ", inp, ": run steps 5.1-5.2b first (run_experiments.sh)")
out  <- args[4]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

T9 <- read.delim(inp, colClasses = c(structure_id = "character"), stringsAsFactors = FALSE)
names(T9)[names(T9) == "norm_high2"] <- "norm_high02"                     # T9 header typo
sym <- read.delim(args[2], header = FALSE)[, 1:2] %>%
  distinct() %>% setNames(c("symbol", "gene_ID")) %>% distinct(gene_ID, .keep_all = TRUE)
T9 <- T9 %>% left_join(sym, by = "gene_ID")
hit_struct <- T9 %>% distinct(structure_id, .keep_all = TRUE) %>%
  filter(!is.na(fdr_rep1_mediumVSlow2), !is.na(fdr_rep2_mediumVSlow2), fdr_rep1_mediumVSlow2 < 0.1, fdr_rep2_mediumVSlow2 < 0.1,
         log2mfc_rep1_mediumVSlow2 > 0, log2mfc_rep2_mediumVSlow2 > 0) %>% pull(structure_id)
stopifnot(length(hit_struct) == 27)

# ---- S35 --------------------------------------------------------------------------------------------------------------
# Bona fide = 4 structures, 21 inserts: around-stop Dark (1119), mIF3 (1195), tadr (1157) + tadr CDS_UTR (104).
# Recovered by exhaustive search over the 8 Dark/mIF3/tadr structures (l35_s22_bonafide_search.R; only set matching
# all 4 published R and p); confirmed by the user 2026-12-04. Old rule (around-stop only, n = 15) did not match.
bona <- T9$structure_id %in% c("1119", "1195", "1157", "104")
grp <- case_when(T9$is_control == "negative" ~ "frameshift", T9$is_control == "positive" ~ "sense", bona ~ "bona-fide", TRUE ~ "other")
fr <- c("ultralow", "low", "medium", "high")
A <- bind_rows(lapply(fr, function(f) tibble(nt_seq_id = T9$nt_seq_id, group = grp, fraction = f,
                                             rep1 = T9[[paste0("logFC_", f, "_rep1")]], rep2 = T9[[paste0("logFC_", f, "_rep2")]])))
wt(A, "S35A_logFC.tsv")
cr <- function(d) { k <- cor.test(d$rep1, d$rep2); tibble(n = nrow(d), r = unname(k$estimate), p = k$p.value) }
S35s <- bind_rows(A %>% group_by(fraction) %>% group_modify(~ cr(.x)) %>% mutate(set = "all"),
                  A %>% filter(group %in% c("frameshift", "sense")) %>% group_by(fraction) %>% group_modify(~ cr(.x)) %>% mutate(set = "controls"),
                  A %>% filter(group == "bona-fide") %>% group_by(fraction) %>% group_modify(~ cr(.x)) %>% mutate(set = "bona-fide")) %>%
  ungroup() %>% mutate(published_r = c(0.25, 0.19, 0.15, 0.26, 0.49, 0.53, -0.05, 0.36, -0.12, -0.04, 0.38, -0.006)[
                         match(paste(set, fraction), paste(rep(c("all", "controls", "bona-fide"), each = 4), rep(fr, 3)))],
                       published_p = c(NA, NA, NA, NA, 0.054, 0.035, 0.85, 0.17, 0.59, 0.87, 0.086, 0.98)[
                         match(paste(set, fraction), paste(rep(c("all", "controls", "bona-fide"), each = 4), rep(fr, 3)))])
wt(S35s, "S35A_correlations.tsv")
BC <- tibble(nt_seq_id = T9$nt_seq_id, group = grp, unsorted1 = T9$norm_Unsorted01, unsorted2 = T9$norm_Unsorted02, plasmid = T9$norm_plasmid)
wt(BC, "S35BC_cpm.tsv")
lc <- function(x, y) { k <- x > 0 & y > 0; t <- cor.test(log10(x[k]), log10(y[k])); tibble(n = sum(k), r = unname(t$estimate), p = t$p.value) }
wt(bind_rows(lc(BC$unsorted1, BC$unsorted2) %>% mutate(panel = "B unsorted rep1 vs rep2", published_r = 0.99),
             lc(BC$unsorted1, BC$plasmid) %>% mutate(panel = "C unsorted rep1 vs plasmid", published_r = 0.81)), "S35BC_correlations.tsv")

# ---- S36 --------------------------------------------------------------------------------------------------------------
i <- T9$current_stop_codon_index
st <- substr(T9$nt_seq, i + 1, i + 3)
cat("S36: stop codon at index+1..+3 equals T9 stop_codon in", sum(st == T9$stop_codon, na.rm = TRUE), "of", sum(!is.na(i)), "inserts\n")
L23 <- tibble(nt_seq_id = T9$nt_seq_id, structure_id = T9$structure_id, is_control = T9$is_control, stop = st,
              up = substr(T9$nt_seq, i - 5, i), down = substr(T9$nt_seq, i + 4, i + 9)) %>%
  filter(is_control == "no", !is.na(i), stop %in% c("TAA", "TAG", "TGA"), nchar(up) == 6, nchar(down) == 6) %>%
  mutate(set = ifelse(structure_id %in% hit_struct, "hits", "library_only"))
wt(L23, "S36_sequences.tsv")
cat("S36: library", nrow(L23), "inserts; hits", sum(L23$set == "hits"), "inserts from", n_distinct(L23$structure_id[L23$set == "hits"]), "structures\n")

# ---- S40 / S41 ----------------------------------------------------------------------------------------------------------
cf <- read.delim(args[3], comment.char = "#", colClasses = c(structure_id = "character"))
fr_lab <- c(ultralow = "Ultra low", Low = "Low", Medium = "Medium", high = "High", Unsorted = "Unsorted", plasmid = "Plasmid")
P <- T9 %>% filter(structure_id %in% cf$structure_id) %>%
  select(structure_id, nt_seq_id, species, stop_codon, wt_dm6_stop, starts_with("norm_")) %>%
  group_by(structure_id) %>% mutate(native = na.omit(wt_dm6_stop)[1]) %>% ungroup() %>%
  pivot_longer(starts_with("norm_"), names_to = "col", values_to = "cpm") %>%
  mutate(base = sub("^norm_(.*?)(0[12])?$", "\\1", col), rep = sub("^.*?(0[12])?$", "\\1", col),
         fraction = factor(fr_lab[base], fr_lab), log10cpm = log10(cpm + 1),
         species = ifelse(species == "dm6", "dmel", species)) %>%
  left_join(cf %>% select(figure, symbol, structure_id) %>% distinct(), by = "structure_id")
wt(P, "S40_S41_cpm.tsv")
FC <- P %>% group_by(figure, symbol, structure_id, stop_codon, native) %>%
  summarise(n_inserts = n_distinct(nt_seq_id),
            log2FC = log2(median(cpm[base == "Medium"] + 1) / median(cpm[base %in% c("ultralow", "Low")] + 1)), .groups = "drop") %>%
  left_join(cf, by = c("figure", "symbol", "structure_id", "stop_codon")) %>%
  mutate(label_match = round(log2FC, 2) == round(published_log2FC, 2), diff = round(log2FC - published_log2FC, 3))
wt(FC, "S40_S41_log2FC.tsv")
cat("S40/S41: log2FC labels reproduced", sum(FC$label_match), "of", nrow(FC), "; max |diff|", max(abs(FC$diff)), "\n")
print(as.data.frame(S35s %>% mutate(across(c(r, p), ~ signif(.x, 3)))))
print(as.data.frame(read.delim(file.path(out, "S35BC_correlations.tsv"))), digits = 3)
