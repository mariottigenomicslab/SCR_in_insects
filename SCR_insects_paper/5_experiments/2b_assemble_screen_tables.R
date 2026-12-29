#!/usr/bin/env Rscript
# Step 5.2b - Supplementary Tables T9 and T7 from the recomputed values.
# T9 = counts + derived columns (step 5.1) + the NB-GLM statistics of each structure (step 5.2), medium and high
#      fraction against low + ultra-low: p (likelihood-ratio test, theta fixed), log2 MEDIAN fold change, BH FDR.
# T7 = the authors' record of selected hits; the script STOPS unless its screening rows are exactly the recomputed
#      hits (FDR < 0.1 and log2 fold change > 0 in both replicates, medium fraction).
# Usage: Rscript --vanilla 5_experiments/2b_assemble_screen_tables.R <data_dir> <stats_dir>
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(TRUE); stopifnot(length(args) == 2); D <- args[1]; S <- args[2]
T9 <- read.delim(file.path(D, "T9_counts.tsv.gz"), check.names = FALSE, stringsAsFactors = FALSE, quote = "")
st <- read.delim(file.path(S, "codon_rt_analysis_asrun.tsv"), stringsAsFactors = FALSE)
for (comp in c("mediumVSlow2", "highVSlow2")) for (r in 1:2) {
  s <- st[st$comp == comp & st$rep == r, ]; i <- match(as.character(T9$structure_id), as.character(s$structure_id))
  T9[[sprintf("p_rep%d_%s", r, comp)]]       <- s$p_theta_fixed[i]
  T9[[sprintf("log2mfc_rep%d_%s", r, comp)]] <- s$log2mfc_median[i]      # kept where the model failed (as published)
  T9[[sprintf("fdr_rep%d_%s", r, comp)]]     <- s$fdr_theta_fixed[i]
}
con <- gzfile(file.path(D, "T9_screen.tsv.gz"), "w"); write.table(T9, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
hits <- T9 %>% filter(fdr_rep1_mediumVSlow2 < 0.1, fdr_rep2_mediumVSlow2 < 0.1, log2mfc_rep1_mediumVSlow2 > 0,
                      log2mfc_rep2_mediumVSlow2 > 0) %>% distinct(structure_id, gene_ID)
T7 <- read.delim(file.path(D, "T7_hits.tsv"), check.names = FALSE, quote = "")
recorded <- T7$structure_id[grepl("screening", T7$Assay)]
if (!setequal(as.character(recorded), as.character(hits$structure_id)))
  stop("T7 screening rows differ from the recomputed hits: ", paste(setdiff(recorded, hits$structure_id), collapse = ","),
       " | ", paste(setdiff(hits$structure_id, recorded), collapse = ","))
cat(sprintf("T9 %d inserts x %d columns; hits %d elements / %d genes = T7 screening rows\n",
            nrow(T9), ncol(T9), nrow(hits), n_distinct(hits$gene_ID)))
