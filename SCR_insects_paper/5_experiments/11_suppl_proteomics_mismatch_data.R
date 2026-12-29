#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l50_s33_mismatch_data.R (working project). Change: paths are arguments
#   (Figure 4 peptide table, amino-acid table, output folder), and codons tied at the minimal distance are counted
#   once per position class (bug fix).
# =============================================================================
# Supplementary Figure S47 - step 50: codon-anticodon mismatch position of amino acids incorporated at the stop codon
# (processing only; plot: l60_s33_mismatch_plot.R).
# Category: bioRxiv v1 original analysis (proteomics; uses no tier, so it does not depend on the catalogue version).
# Change class: faithful reproduction (port) of readthrough_insects/R/Readthrough_project/final_paper_figures.Rmd
#   l.13490-13700 ("plot hyperscore and peptideprophet"; output mismtached_per_codon_with_peptide_prophet_short_removed.pdf).
# Input: results/shared/fig4_proteomics/fig4_final_data.rds = the Rmd's `final_data` after the same steps (precursor
#   table FDR 0.01, stop codon per transcript, peptide location, extension length >= 4 codons "short removed"); built
#   by workflow/figures/fig4_panels.R (validated: identical plotted data to the published Fig. 4). data/inputs/figures/amino_acids.tsv.
# Steps (as in the Rmd): peptides with a Replaced_AA; each amino acid -> all its codons; mismatch positions vs the stop
#   codon; per gene x amino acid x stop codon keep only the codon(s) at minimal distance; label "1", "2", "3", "1+2", ...
#   Heatmaps: # spectra = sum N_Spectra; # genes = sum over amino acids of distinct genes; spectra/gene = median over
#   amino acids of (spectra / genes). Codons tied at the minimal distance are counted once per position class;
#   the "published" numbers printed at the end are those of the earlier counting.
# Output: results/suppl_wetlab/proteomics/S33_points.tsv, S47_heatmap.tsv. Usage: Rscript l50_s33_mismatch_data.R [repo_root]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 11_suppl_proteomics_mismatch_data.R <fig4_final_data.rds> <amino_acids.tsv> <out_dir>")
out  <- args[3]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)

fd <- readRDS(args[1])
fa <- fd[fd$Replaced_AA != "" & !is.na(fd$Replaced_AA), ]
aa <- read.delim(args[2]); colnames(aa)[4] <- "Replaced_AA"; colnames(aa)[1] <- "Codon"
fa$row_id <- seq_len(nrow(fa))
fa <- merge(fa, aa[, c("Replaced_AA", "Codon")], "Replaced_AA", all.x = TRUE)
pos_diff <- function(a, b) which(strsplit(a, "")[[1]] != strsplit(b, "")[[1]])
fa$positions <- mapply(pos_diff, fa$stop_codon, fa$Codon, SIMPLIFY = FALSE)
fa$distance  <- lengths(fa$positions)
fa <- fa %>% group_by(gene_ID, Replaced_AA, stop_codon) %>% filter(distance == min(distance, na.rm = TRUE)) %>% ungroup()
fa$positions_label <- factor(sapply(fa$positions, function(x) paste(sort(x), collapse = "+")),
                             levels = c("1", "2", "3", "1+2", "1+3", "2+3", "1+2+3"))
# One row per peptide row and mismatch-position class. Codons tied at the same positions are one observation; codons
# tied at different positions stay in both classes (ambiguous), once in each.
if (Sys.getenv("FIG4_COUNT_TIED_CODONS") != "1") fa <- fa[!duplicated(fa[, c("row_id", "positions_label")]), ]
pts <- fa %>% select(gene_ID, symbol, stop_codon, Replaced_AA, Codon, positions_label, PeptideProphet_Probability, N_Spectra, Peptide, Dataset)
wt(pts, "S33_points.tsv")
hm <- fa %>% group_by(stop_codon, positions_label, Replaced_AA) %>%
  summarise(n_spectra = sum(N_Spectra, na.rm = TRUE), n_genes = n_distinct(gene_ID), .groups = "drop") %>%
  mutate(spectra_per_gene = n_spectra / n_genes) %>%
  group_by(stop_codon, positions_label) %>%
  summarise(n_spectra = sum(n_spectra), n_genes = sum(n_genes), spectra_per_gene = round(median(spectra_per_gene), 2), .groups = "drop")
wt(hm, "S47_heatmap.tsv")
pub <- c(TAA = "119 10 48 141 48 38 12 | 21 7 7 46 17 17 9", TAG = "274 14 46 77 50 24 18 | 23 8 7 34 12 10 6",
         TGA = "310 1 241 43 2 8 | 26 1 12 13 1 4")
for (s in c("TAA", "TAG", "TGA")) { h <- hm[hm$stop_codon == s, ]
  cat(s, ": port", paste(h$n_spectra, collapse = " "), "|", paste(h$n_genes, collapse = " "), "  published", pub[[s]], "\n") }
