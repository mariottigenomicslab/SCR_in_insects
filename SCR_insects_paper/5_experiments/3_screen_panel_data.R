#!/usr/bin/env Rscript
# RELEASE COPY of workflow/fig3_screen_luciferase/12_screen_panel_data.R (working project). Change: paths are arguments
#   (data folder, stats folder, gene symbol table); the analysis code is unchanged (behaviour-preserving refactor).
# Fig. 3D-G - step 12: data for the screen panels (C18). Processing only; plotting is in 30_fig3_panels.R.
# Category: bioRxiv v1 original analysis. Change class: RECONSTRUCTION from the figure legend + T9
#   (the original plotting code for D-G is not available; choices below are read off the published panels).
# Inputs: results/fig3_screen_luciferase/data/T9_screen.tsv.gz; stats/codon_rt_analysis_asrun.tsv (step 11);
#   1_input_data/metadata/screen_gene_symbols.tsv (FBgn -> symbol).
# Choices (reconstruction):
#   D  native structures (is_control == "no") per location, library vs hits (27, step 11 / T9 rule), % of each set.
#   E  log10(CPM + 1) of T9 norm_* columns, both sorting replicates pooled; frameshift = T9 negative controls,
#      sense = positive controls, bona fide = all inserts of the around-stop structures of Dark, mIF3, tadr.
#   F  Dark around-stop structure (1119), native-stop inserts (one per species), log10(CPM + 1), both replicates.
#   G  signed log10(FDR) = sign(log2mfc) * -log10(FDR), mediumVSlow2, rep1 vs rep2, PUBLISHED T9 values
#      (step 11 reproduces them); "significant" per replicate = FDR < 0.1 and log2mfc > 0.
#      Labels: blue = validated genes (luciferase), grey = known SCR genes not significant (as in the figure).
# Outputs: results/fig3_screen_luciferase/stats/panelD_composition.tsv, panelE_controls.tsv, panelF_dark.tsv,
#   panelG_replicates.tsv
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 3_screen_panel_data.R <data_dir> <stats_dir> <screen_gene_symbols.tsv>")
out  <- args[2]
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

T9 <- read.delim(file.path(args[1], "T9_screen.tsv.gz"),
                 colClasses = c(structure_id = "character"), stringsAsFactors = FALSE)
names(T9)[names(T9) == "norm_high2"] <- "norm_high02"            # T9 header typo
sym <- read.delim(args[3], header = FALSE)[, 1:2] %>%
  distinct() %>% setNames(c("symbol", "gene_ID")) %>% distinct(gene_ID, .keep_all = TRUE) %>%
  mutate(symbol = recode(symbol, hdc = "heca"))   # r5.57 symbol hdc = current FlyBase 'heca' (headcase), as in the figure
struct <- T9 %>% filter(!is.na(structure_id)) %>% distinct(structure_id, .keep_all = TRUE) %>% left_join(sym, by = "gene_ID")

# hits (published rule on T9 columns; identical set from the as-run port, step 11)
hit <- function(f1, l1, f2, l2) !is.na(f1) & !is.na(f2) & f1 < 0.1 & f2 < 0.1 & l1 > 0 & l2 > 0
struct <- struct %>% mutate(hit = hit(fdr_rep1_mediumVSlow2, log2mfc_rep1_mediumVSlow2,
                                      fdr_rep2_mediumVSlow2, log2mfc_rep2_mediumVSlow2))

# ---- D -------------------------------------------------------------------------------------------------------
loc_lab <- c(around_stop = "around stop", CDS = "CDS", CDS_UTR = "CDS & 3'UTR", UTR = "3'UTR")
D <- struct %>% filter(is_control == "no") %>%
  summarise(library = n(), hits = sum(hit), .by = location) %>%
  pivot_longer(c(library, hits), names_to = "set", values_to = "n") %>%
  group_by(set) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(location_label = loc_lab[location])
wt(D, "panelD_composition.tsv")

# ---- E -------------------------------------------------------------------------------------------------------
fr <- c(ultralow = "Ultralow", Low = "Low", Medium = "Medium", high = "High")
bona <- struct %>% filter(symbol %in% c("Dark", "mIF3", "tadr"), location == "around_stop") %>% pull(structure_id)
E <- T9 %>% filter(is_control != "no" | structure_id %in% bona) %>%
  mutate(group = case_when(is_control == "negative" ~ "frameshift", is_control == "positive" ~ "sense",
                           TRUE ~ "bona-fide")) %>%
  dplyr::select(nt_seq_id, structure_id, gene_ID, group, starts_with("norm_")) %>%
  pivot_longer(starts_with("norm_"), names_to = "col", values_to = "cpm") %>%
  mutate(base = sub("^norm_(.*?)(0[12])?$", "\\1", col),
         rep = suppressWarnings(as.integer(sub(".*(0[12])$", "\\1", col))),
         fraction = factor(ifelse(base %in% names(fr), fr[base], ifelse(base == "Unsorted", "Unsorted", "Plasmid")),
                           levels = c(fr, "Unsorted", "Plasmid")),
         log10cpm = log10(cpm + 1)) %>% filter(!is.na(cpm))
wt(E, "panelE_controls.tsv")

# ---- F -------------------------------------------------------------------------------------------------------
sp_lab <- c(dm6 = "D.mel", droEre2 = "D.ere", droKik2 = "D.kik")
Fd <- T9 %>% filter(structure_id == "1119") %>%
  group_by(structure_id) %>% tidyr::fill(wt_dm6_stop, .direction = "downup") %>% ungroup() %>%
  filter(stop_codon == wt_dm6_stop, mutation_pattern != "pattern_2") %>%
  dplyr::select(nt_seq_id, species, starts_with("norm_")) %>%
  pivot_longer(starts_with("norm_"), names_to = "col", values_to = "cpm") %>%
  mutate(base = sub("^norm_(.*?)(0[12])?$", "\\1", col),
         fraction = factor(ifelse(base %in% names(fr), fr[base], ifelse(base == "Unsorted", "Unsorted", "Plasmid")),
                           levels = c(fr, "Unsorted", "Plasmid")),
         species_label = ifelse(species %in% names(sp_lab), sp_lab[species], species), log10cpm = log10(cpm + 1))
wt(Fd, "panelF_dark.tsv")

# ---- G -------------------------------------------------------------------------------------------------------
validated <- c("nAChRalpha1", "Adgf-A", "yem", "Dark", "tadr", "mIF3", "unc80", "bi", "CG6282")
known_ns  <- c("vvl", "kel", "tj", "heca", "Syn")
G <- struct %>% filter(!is.na(fdr_rep1_mediumVSlow2), !is.na(fdr_rep2_mediumVSlow2), is_control == "no") %>%
  mutate(x = sign(log2mfc_rep1_mediumVSlow2) * -log10(fdr_rep1_mediumVSlow2),
         y = sign(log2mfc_rep2_mediumVSlow2) * -log10(fdr_rep2_mediumVSlow2),
         sig1 = fdr_rep1_mediumVSlow2 < 0.1 & log2mfc_rep1_mediumVSlow2 > 0,
         sig2 = fdr_rep2_mediumVSlow2 < 0.1 & log2mfc_rep2_mediumVSlow2 > 0,
         n_sig = factor(paste0(sig1 + sig2, "rep"), levels = c("0rep", "1rep", "2rep")),
         symbol_plot = ifelse(symbol == "nAChRalpha1", "nAChR\u03b11", symbol)) %>%
  group_by(symbol) %>%
  mutate(label = case_when(                                      # one label per gene: its strongest structure
    symbol %in% validated & hit & (x + y) == suppressWarnings(max((x + y)[hit])) ~ "validated",
    symbol %in% known_ns & !any(hit) & (x + y) == max(x + y) ~ "known_ns",
    TRUE ~ NA_character_)) %>% ungroup() %>%
  dplyr::select(structure_id, gene_ID, symbol, symbol_plot, location, x, y, sig1, sig2, n_sig, hit, label)
wt(G, "panelG_replicates.tsv")

cat("D:\n"); print(as.data.frame(D))
cat("E: points per group x fraction\n"); print(table(E$group, E$fraction))
cat("F: species", paste(unique(Fd$species_label), collapse = ","), "; rows", nrow(Fd), "\n")
cat("G:", nrow(G), "structures;", paste(names(table(G$n_sig)), table(G$n_sig), collapse = "  "),
    "; labelled:", paste(na.omit(G$symbol[!is.na(G$label)]), collapse = ","), "\n")
