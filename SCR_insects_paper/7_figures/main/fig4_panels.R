#!/usr/bin/env Rscript
# =============================================================================
# Figure 4 panels (paper Figure 4 = user file figure5_v5.pdf) - "Proteomics reveals amino acids incorporated at stop
# codons during SCR". Ported from final_paper_figures.Rmd l.12150-13487 ("march / no filtering / last cleavage / short
# removed" versions). Panel F (SCR proteins per tissue; stat_on_metadata_proteomics.R) does not use tiers and is kept
# as published.
#
# Usage: Rscript --vanilla workflow/figures/fig4_panels.R <run dir> <out dir>
#   tiers from <run dir>/c06_scoring/scored_candidates_T3.tsv (published: final_score >= 12/8/4; R2: tier_group)
# Inputs: peptide table (1.5 GB, read in place; md5 in docs/DATA_INVENTORY.md), data/inputs/figures/
#   transcripts_stop_codons_true_negative_all.txt, transcript_length_main_second.txt, amino_acids.tsv
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(data.table) })
# Revision fixes (FIG_REVISION_FIXES=1; user approval 2026-12-04, paper/qc/figure_audit_r1.md). Default off, so the
# faithful/published-layout outputs stay byte-identical; with the switch on, outputs must get NEW file names.
REV <- Sys.getenv("FIG_REVISION_FIXES") == "1"

args <- commandArgs(TRUE); stopifnot(length(args) >= 2)
run <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
FIG <- file.path(WP, "data/inputs/figures")
PEPTIDES <- Sys.getenv("FIG4_PEPTIDES")   # proteomics precursor table; set in config/local.env (only read when no FIG4_PEPTIDE_CACHE)
w <- function(x, f) { x <- as.data.frame(x); for (cn in names(x)) if (is.character(x[[cn]]) || is.factor(x[[cn]])) x[[cn]] <- gsub("\n", " ", as.character(x[[cn]]))
  write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }
TIER_LEVELS <- c("tier1", "tier2", "tier3", "tier4", "non\nSCR")
TIER_COLS <- c("tier1" = "#5e3c99", "tier2" = "#b2abd2", "tier3" = "#fdb863", "tier4" = "#e66101", "non\nSCR" = "grey")
panels <- list()
# Each peptide row is counted once in the amino-acid spectra sums. Every amino acid is matched to all its codons and all
# codons tied at the minimal distance to the stop are kept; counting those rows would count the spectra once per tied
# codon. FIG4_COUNT_TIED_CODONS=1 reproduces the counting of the first preprint version.
TIED <- Sys.getenv("FIG4_COUNT_TIED_CODONS") == "1"

# ---- tiers ----
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE); sc <- sc[sc$how_many_models_predicted != 0, ]
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc))))) sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
conserved <- read.delim(file.path(WP, "data/inputs/curated_repo/tables/flybase_scr_genes_converted_to_old_version.tsv"))$primary_old

# ---- peptide table -> final_data (Rmd l.12150-12232) ----
cols <- c("Precursor_Id", "Peptide", "Hyperscore", "PeptideProphet_Probability", "Dataset", "N_Spectra", "Cat", "Protein",
          "Peptide_Start", "Peptide_End", "Covers_Stop", "Replaced_AA")
# Peptide cache (2026-12-02, behaviour-preserving): the peptide table is in a protected location and 1.5 GB. Everything
# below except the tier column is tier-independent, so if FIG4_PEPTIDE_CACHE names the fig4_final_data.rds of an earlier
# run, its rows are reused (same row order) and only tier_group is re-assigned from this run (match by gene_ID).
CACHE <- Sys.getenv("FIG4_PEPTIDE_CACHE")
if (nzchar(CACHE)) {
  fd <- readRDS(CACHE); fd$tier_group <- sc$tier_group[match(fd$gene_ID, sc$gene_ID)]
  message("peptide rows from cache ", CACHE)
} else {
  pep <- fread(PEPTIDES, select = cols, showProgress = FALSE)
  pep[, c("transcript_id", "gene_ID", "symbol", "stop_index", "detected_SCR") := tstrsplit(Protein, "__", fixed = TRUE)]
  pep[, stop_index := as.numeric(sub("^[^_]*_", "", stop_index))]
  stops <- read.delim(file.path(FIG, "transcripts_stop_codons_true_negative_all.txt"), header = FALSE)
  colnames(stops) <- c("transcript_id", "stop_codon", "nt_after", "nt_before", "6nt_context")
  fd <- merge(as.data.frame(pep), stops, "transcript_id", all.x = TRUE)
  fd <- merge(fd, sc[, c("gene_ID", "tier_group")], "gene_ID", all.x = TRUE)
  fd$Peptide_End <- as.numeric(fd$Peptide_End)
  fd$peptide_location <- ifelse(fd$Peptide_End + 1 < fd$stop_index, "main_orf", "second_orf")
  fd$jungreis_detected <- ifelse(fd$gene_ID %in% conserved, "Jungreis", "Not_Jungreis")
  tl <- read.delim(file.path(FIG, "transcript_length_main_second.txt"), header = FALSE); colnames(tl) <- c("transcript_id", "main_orf", "second_orf")
  tl <- tl %>% pivot_longer(c(main_orf, second_orf), names_to = "peptide_location", values_to = "length_orf")
  fd <- merge(fd, tl, c("transcript_id", "peptide_location"), all.x = TRUE)
  fd$symbol <- AnnotationDbi::mapIds(org.Dm.eg.db::org.Dm.eg.db, keys = as.character(fd$gene_ID), column = "SYMBOL", keytype = "FLYBASE", multiVals = "first")
  fd <- fd[!is.na(fd$length_orf) & fd$length_orf >= 4, ]                     # "short removed" (Rmd l.12205)
  rm(pep); invisible(gc())
}
message(format(Sys.time(), "%H:%M:%S"), "  final_data rows: ", nrow(fd))

# ---- amino acid at the stop (Rmd l.12205-12260) ----
aa_tab <- read.delim(file.path(FIG, "amino_acids.tsv")); colnames(aa_tab)[4] <- "Replaced_AA"; colnames(aa_tab)[1] <- "Codon"
fa <- fd[fd$Replaced_AA != "" & !is.na(fd$Replaced_AA), ]
fa$row_id <- seq_len(nrow(fa))
fa <- merge(fa, aa_tab[, c("Replaced_AA", "Codon")], "Replaced_AA", all.x = TRUE)
cdist <- function(a, b) { x <- strsplit(a, "")[[1]]; y <- strsplit(b, "")[[1]]; if (length(x) != length(y)) return(list(NA, NA)); d <- which(x != y); list(length(d), paste(d, collapse = ",")) }
dd <- mapply(cdist, fa$stop_codon, fa$Codon, SIMPLIFY = FALSE)
fa$distance <- sapply(dd, `[[`, 1); fa$positions <- sapply(dd, `[[`, 2)
fa <- fa %>% group_by(gene_ID, Replaced_AA, stop_codon) %>% mutate(minimla_distance = min(distance, na.rm = TRUE)) %>% ungroup()
fa <- fa[!is.na(fa$distance) & fa$distance == fa$minimla_distance, ]
once <- if (TIED) fa else fa[!duplicated(fa$row_id), ]     # spectra sums; fa itself keeps the tied codons (distance boxes)
w(fa[, c("gene_ID", "symbol", "tier_group", "stop_codon", "Replaced_AA", "Codon", "distance", "positions", "row_id", "N_Spectra", "Peptide", "Dataset", "peptide_location")], "fig4_stop_aa_peptides.tsv")

# ================= C: amino acids incorporated at each stop: spectra (top) and genes (bottom) per tier (Rmd l.12300-12384) =================
s_pep <- once %>% group_by(stop_codon, Replaced_AA, tier_group) %>% summarise(count = sum(N_Spectra), .groups = "drop")
s_sub <- fa[!duplicated(fa[, c("gene_ID", "Replaced_AA")]), ] %>% group_by(stop_codon, Replaced_AA, tier_group) %>% summarise(count = n(), .groups = "drop")
fix_t <- function(d) { d$tier_group <- factor(ifelse(is.na(d$tier_group), "non\nSCR", d$tier_group), levels = TIER_LEVELS); d }
dC <- merge(fix_t(s_pep), fix_t(s_sub), c("stop_codon", "Replaced_AA", "tier_group"), suffixes = c("_peptides", "_sub")) %>%
  pivot_longer(c(count_peptides, count_sub), names_to = "variable", values_to = "value") %>% mutate(variable = factor(variable, levels = c("count_peptides", "count_sub")))
w(dC, "fig4C_data.tsv")
# The y-axis labels of panel C come from the base page of the published layout (maximum 304). Keep that range, so the
# redrawn bars match the printed axis.
axis_keep <- data.frame(variable = factor("count_peptides", levels = levels(dC$variable)), stop_codon = "TGA", Replaced_AA = "R", value = 304)
panels$C <- ggplot(dC, aes(x = Replaced_AA, y = value, fill = tier_group)) + geom_col() +
  geom_blank(data = axis_keep, aes(x = Replaced_AA, y = value), inherit.aes = FALSE) +
  facet_grid(rows = vars(variable), cols = vars(stop_codon), scales = "free_y") + labs(x = "", y = "", fill = "") +
  scale_fill_manual(values = TIER_COLS) + theme_classic(base_size = 20) +
  theme(legend.position = "none", axis.text = element_text(color = "black"), strip.text.y = element_blank())
annot <- fa %>% distinct(stop_codon, Replaced_AA, distance, positions) %>% mutate(y_num = c(0, 100, 200)[distance], wobble_label = ifelse(distance == 1, paste0("+", positions), NA))
w(annot, "fig4C_codon_distance.tsv")

# ================= B: % of genes with peptides in canonical CDS / SCR extension per tier, by conservation (Rmd l.12596-12725) =================
# denominator = genes with any peptide in the tier (as originally); labels = gene counts. The original merge with
# `length_of_extension` only carries length columns that are not plotted and is omitted.
g <- fd %>% mutate(tier_group = factor(ifelse(is.na(tier_group), "non\nSCR", tier_group), levels = TIER_LEVELS)) %>%
  distinct(gene_ID, peptide_location, tier_group, jungreis_detected)
tot <- g %>% group_by(tier_group) %>% summarise(total_genes = n_distinct(gene_ID), .groups = "drop")
dB <- g %>% group_by(tier_group, peptide_location, jungreis_detected) %>% summarise(value = n_distinct(gene_ID), .groups = "drop") %>%
  left_join(tot, "tier_group") %>% mutate(proportion = value / total_genes * 100,
  peptide_location = ifelse(peptide_location == "main_orf", "Canonical ORF", "SCR extension"))
w(dB, "fig4B_data.tsv")
panels$B <- ggplot(dB, aes(x = tier_group, y = proportion, fill = jungreis_detected, group = jungreis_detected)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.3) +
  geom_label(aes(label = value), position = position_stack(vjust = 0.5), size = 5, fill = scales::alpha("white", 0.7), label.size = 0, label.padding = unit(0.01, "lines")) +
  scale_fill_manual(name = "", values = c("Jungreis" = "black", "Not_Jungreis" = "grey")) + facet_wrap(~peptide_location, scales = "free_y") +
  labs(x = "", y = "% of genes with peptide in ORF") + theme_classic(base_size = 20) + theme(legend.position = "bottom", axis.text = element_text(color = "black"))

# ================= E: genes with most stop-codon spectra (top 8 per stop): amino acids + evidence dots (Rmd l.12385-12571) =================
ext_noaa <- fd %>% filter(peptide_location == "second_orf", Replaced_AA == "") %>% distinct(symbol)
fe <- fd[fd$Replaced_AA != "" & !is.na(fd$Replaced_AA), ]
fe$ribo_detected <- fe$gene_ID %in% sc$gene_ID                                    # = in the scored set (T3): tier-dependent
top <- fe %>% group_by(gene_ID, symbol, stop_codon, jungreis_detected, ribo_detected) %>% summarise(count = sum(N_Spectra), .groups = "drop") %>%
  group_by(stop_codon) %>% slice_max(order_by = count, n = 8, with_ties = FALSE) %>% ungroup()
top_genes <- unique(top$symbol)
dE <- fe[fe$symbol %in% top_genes, ] %>% group_by(gene_ID, symbol, Replaced_AA, stop_codon) %>% summarise(count = sum(N_Spectra), .groups = "drop") %>%
  mutate(symbol = factor(symbol, levels = top_genes))
aa_totals <- dE %>% group_by(Replaced_AA) %>% summarise(total_aa = sum(count), .groups = "drop") %>% arrange(desc(total_aa))
dE$Replaced_AA <- factor(dE$Replaced_AA, levels = aa_totals$Replaced_AA)
annE <- fe %>% filter(symbol %in% top_genes) %>% distinct(symbol, ribo_detected, jungreis_detected, stop_codon) %>%
  mutate(jungreis_detected = jungreis_detected == "Jungreis", peptide_beyond_the_stop_detected = symbol %in% ext_noaa$symbol, symbol = factor(symbol, levels = top_genes))
w(dE, "fig4E_data.tsv"); w(annE, "fig4E_evidence.tsv"); w(aa_totals, "fig4E_aa_totals.tsv")
panels$E <- ggplot(dE, aes(x = symbol, y = count, fill = Replaced_AA)) + geom_col() + facet_grid(~stop_codon, scales = "free_x", space = "free_x") +
  labs(y = "N of peptides", fill = "", x = "") + theme_classic(base_size = 20)

# ================= D: most reliable SCR genes = conserved & scored (Ribo) & extension peptides (Rmd l.12730-13043) =================
# bars = total extension spectra per gene (ordered), letters = amino acids at the stop, dots = tier, squares = stop codon
prot_genes <- unique(fd$gene_ID[fd$peptide_location == "second_orf"])
hc <- intersect(intersect(conserved, sc$gene_ID), prot_genes)
hd <- fd[fd$gene_ID %in% hc & fd$peptide_location == "second_orf", ]
hd$symbol[hd$gene_ID == "FBgn0026370"] <- "SRPK"                                   # as originally
dD <- hd %>% group_by(gene_ID, symbol, Replaced_AA, length_orf, tier_group, stop_codon) %>% summarise(count = sum(N_Spectra), .groups = "drop") %>%
  group_by(symbol) %>% mutate(total_count = sum(count)) %>% ungroup() %>% arrange(desc(total_count))
genesD <- dD %>% distinct(gene_ID, symbol, tier_group, stop_codon, total_count) %>% arrange(desc(total_count))
w(dD, "fig4D_data.tsv"); w(genesD, "fig4D_genes.tsv")
panels$D <- ggplot(genesD, aes(x = factor(symbol, levels = unique(genesD$symbol)), y = total_count)) + geom_col(fill = "white", colour = "black") +
  scale_y_log10(labels = if (REV) scales::label_comma() else ggplot2::waiver()) + labs(x = "", y = "N spectra") + theme_classic(base_size = 20)   # REV: audit 10

# ================= A: proteins by evidence (left: counts; right: spectra per gene) (Rmd l.13048-13275, 13392-13487) =================
# "Ribo" = gene in the scored set (tier-dependent); "Prot" = peptides in the extension; Stop+ = a peptide covers the stop
dp <- fd %>% group_by(gene_ID) %>% summarise(symbol = dplyr::first(symbol), ribo = any(!is.na(tier_group)), prot = any(peptide_location == "second_orf"),
  jungreis_detected = dplyr::first(jungreis_detected), covers_stop = any(Covers_Stop %in% c("True", TRUE)),
  N_spectras_scr = sum(N_Spectra[peptide_location == "second_orf" & Covers_Stop %in% c("False", FALSE)], na.rm = TRUE),
  N_spectras_stop = sum(N_Spectra[peptide_location == "second_orf" & Covers_Stop %in% c("True", TRUE)], na.rm = TRUE), .groups = "drop") %>%
  mutate(detection_class = case_when(ribo & prot ~ "Ribo + Proteomics", ribo & !prot ~ "Ribo only", !ribo & prot ~ "Proteomics only", TRUE ~ NA_character_),
         x_group = case_when(detection_class == "Ribo + Proteomics" & covers_stop ~ "Ribo&Prot\nStop+", detection_class == "Ribo + Proteomics" & !covers_stop ~ "Ribo&Prot\nStop-",
                             detection_class == "Proteomics only" & covers_stop ~ "Prot\nStop+", detection_class == "Proteomics only" & !covers_stop ~ "Prot\nStop-", TRUE ~ NA_character_),
         value_N_spectras = ifelse(covers_stop, N_spectras_stop, N_spectras_scr)) %>% filter(!is.na(x_group)) %>%
  mutate(x_group = factor(x_group, levels = c("Ribo&Prot\nStop+", "Ribo&Prot\nStop-", "Prot\nStop+", "Prot\nStop-")),
         jungreis_detected = factor(jungreis_detected, levels = c("Jungreis", "Not_Jungreis"), labels = c("Conserved", "Non-conserved")))
dA <- dp %>% count(x_group, jungreis_detected, name = "n_proteins") %>% complete(x_group, jungreis_detected, fill = list(n_proteins = 0))
w(dA, "fig4A_counts.tsv"); w(dp[, c("gene_ID", "symbol", "x_group", "jungreis_detected", "value_N_spectras")], "fig4A_spectra_per_gene.tsv")
panels$A_counts <- ggplot(dA, aes(x = x_group, y = pmax(n_proteins, 1), fill = jungreis_detected)) + geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_y_log10() + scale_fill_manual(values = c("Conserved" = "#1D700F", "Non-conserved" = "grey")) + theme_classic(base_size = 20)
dpv <- dp[!is.na(dp$value_N_spectras) & dp$value_N_spectras > 0, ]
sv <- dpv %>% group_by(x_group, jungreis_detected) %>% summarise(median_N_spectras = median(value_N_spectras), .groups = "drop")
panels$A_spectra <- ggplot(dpv, aes(x = x_group, y = value_N_spectras, fill = jungreis_detected, color = jungreis_detected)) +   # Rmd l.13436-13478
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.5) +
  geom_point(data = sv, aes(y = median_N_spectras), position = position_dodge(width = 0.8), size = 3, shape = 21, fill = "white") +
  scale_fill_manual(values = c("Conserved" = "black", "Non-conserved" = "grey90")) + scale_color_manual(values = c("Conserved" = "black", "Non-conserved" = "grey50")) +
  scale_y_log10(breaks = c(1, 10, 100, 500), labels = c("1", "10", "100", "500")) + theme_classic(base_size = 20)

saveRDS(list(panels = panels, final_data_rows = nrow(fd)), file.path(out, "fig4_panels.rds"))
saveRDS(fd, file.path(out, "fig4_final_data.rds"))
message("Figure 4 panels written to ", out, ": ", paste(names(panels), collapse = ", "))
