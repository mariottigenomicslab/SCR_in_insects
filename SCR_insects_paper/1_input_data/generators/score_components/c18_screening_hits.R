#!/usr/bin/env Rscript
# =============================================================================
# C18 (partial) - Screening hits used by the scoring stage ("a" in the original code)
#
# Purpose
#   Elements whose reporter construct enriched in the medium-eGFP fraction relative to the
#   (ultra)low fractions with FDR < 0.1 and log2 fold change > 0 in BOTH sorting replicates.
#   The scoring stage re-includes these genes ("hits from screening") so that library genes
#   which dropped out after the ML was modified are still scored (for the Atlas).
#
# RECONSTRUCTION, not original input: the original object came from the NB-GLM table
#   `codon_rt_analysis_DGM` (not available in the project). Here the same selection is applied
#   to the per-structure statistics of Supplementary Table T9, recomputed from the raw counts (step 5)
#   (columns *_rep{1,2}_mediumVSlow2). Expected: 27 structures / 21 genes.
#
# Output: results/shared/c18_screening_hits/screening_hits_medium_vs_low.tsv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("config/paths.R")
# release generator: the output folder can be set with GEN_OUT
out <- Sys.getenv("GEN_OUT", unset = PATHS$out_c18); dir.create(out, recursive = TRUE, showWarnings = FALSE)

# release: the T9 recomputed from the raw counts by step 5 (not the published Excel file)
t9_file <- Sys.getenv("SCREEN_T9"); if (!file.exists(t9_file)) stop("set SCREEN_T9 to <results>/5_experiments/data/T9_screen.tsv.gz (run step 5)")
t9 <- read.delim(t9_file, check.names = FALSE, quote = "")

hits <- t9 %>%
  filter(!is.na(fdr_rep1_mediumVSlow2) | !is.na(fdr_rep2_mediumVSlow2)) %>%
  distinct(structure_id, .keep_all = TRUE) %>%                 # statistics are per structure, repeated per insert
  filter(fdr_rep1_mediumVSlow2 < 0.1 & log2mfc_rep1_mediumVSlow2 > 0 &
         fdr_rep2_mediumVSlow2 < 0.1 & log2mfc_rep2_mediumVSlow2 > 0) %>%
  select(structure_id, gene_ID, location, log2mfc_rep1_mediumVSlow2, fdr_rep1_mediumVSlow2,
         log2mfc_rep2_mediumVSlow2, fdr_rep2_mediumVSlow2)
write.table(hits, file.path(out, "screening_hits_medium_vs_low.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Screening hits: ", nrow(hits), " structures, ", length(unique(hits$gene_ID)), " genes")
