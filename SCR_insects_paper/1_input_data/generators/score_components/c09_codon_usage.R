#!/usr/bin/env Rscript
# =============================================================================
# C09 - Codon usage metrics (GC, GC3, CAI) for the main ORF and the readthrough extension
#
# Biological purpose
#   Score features v-viii (C06) ask whether the main ORF and the extension of a candidate use
#   codons the way programmed-SCR genes do: GC3 (share of codons ending in G/C) and CAI (codon
#   adaptation index: similarity of codon usage to highly expressed genes). The CAI reference set
#   is the top 25 % of genes by mean Ribo-Seq coverage of the main ORF.
#
# Provenance (faithful reproduction)
#   Extract of the GC/GC3/CAI path of the author's script
#   R/Readthrough_project/collect_data_for_background_for _individual_gene_report.R (2026-02-21; copy, md5 28318dcb,
#   in workflow/scripts/c09_original/), which wrote info_about_metrics_background2_with_CAI.tsv, read by C06.
#   Kept: input rounding to 3 significant digits, GC / GC3 formulas and format(nsmall = 2), the CAI reference
#   rule (top 25 % by mean_coverage of the main ORF among transcripts that also have a second-ORF row,
#   ties broken by order), cubar defaults, the main/second pivot and first-row-per-gene de-duplication.
#   Left out (not read by C06; inputs not in the project): Riboseq_detected (needs the ML output), conservation
#   columns seq_identity_* and Conservation.* (2023 tables of the original project; C06 uses the 2026 info_about_positions_* tables),
#   the plots, and the abandoned SCUO code (original l. 319-650).
#   Not in the original: library() calls (the original relied on an interactive session).
#
# Inputs : data/inputs/figures/table_for_r_with_all_sequences_with_more_info.tsv (sequences per region),
#          PATHS$features_all, PATHS$features_ultrastop (Ribo-Seq region statistics; CAI reference set)
# Output : results/shared/c09_codon_usage/info_about_metrics_codon_usage.tsv (+ cai_reference_transcripts.txt,
#          sessionInfo.txt)
# Note   : cubar version used by the author is unknown; this run uses cubar 1.2.0 (environments/README.md).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(stringr); library(reshape2); library(cubar) })
source("config/paths.R")
log_msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

seq_table <- p("data/inputs/figures/table_for_r_with_all_sequences_with_more_info.tsv")
out <- Sys.getenv("SCR_C09_OUT", unset = p("results/shared/c09_codon_usage"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ---- sequences (original l. 68-69) ----------------------------------------------
tab <- read.delim(seq_table)
tab <- tab %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
log_msg("sequence table: ", nrow(tab), " rows; regions: ", paste(names(table(tab$region)), table(tab$region), collapse = ", "))

# ---- GC, GC without 3rd positions, GC3 (original l. 73-143) -----------------------
GC_content <- function(sequence) {
  num_g <- str_count(sequence, "G"); num_c <- str_count(sequence, "C")
  format((num_g + num_c) / str_length(sequence) * 100, nsmall = 2)
}
GC_content_no3 <- function(seq) {
  seq_no3 <- paste0(strsplit(seq, "")[[1]][(1:nchar(seq)) %% 3 != 0], collapse = "")
  format((str_count(seq_no3, "G") + str_count(seq_no3, "C")) / nchar(seq_no3) * 100, nsmall = 2)
}
GC3_calc <- function(seq) {                     # NA for sequences shorter than 15 nt
  if (nchar(seq) < 15) return(NA)
  last <- str_sub(seq, seq(3, nchar(seq), by = 3), seq(3, nchar(seq), by = 3))
  # original loops i = 1, 4, ... <= nchar - 2 and takes nt i + 2: identical positions
  format(sum(last %in% c("G", "C")) / (nchar(seq) / 3) * 100, nsmall = 2)
}
tab$gc_content     <- sapply(tab$rna_seq, GC_content)
tab$gc_content_no3 <- as.numeric(sapply(tab$rna_seq, GC_content_no3))
tab$GC3            <- lapply(tab$rna_seq, GC3_calc)

# ---- CAI (original l. 151-223) ------------------------------------------------------
st <- read.delim(PATHS$features_all, stringsAsFactors = FALSE)
st_tn <- read.delim(PATHS$features_ultrastop, stringsAsFactors = FALSE)
st_tn <- st_tn[!(st_tn$SCR_status == "YES"), ]                 # remove the 5 Jungreis genes from true negatives
st <- rbind(st, st_tn)
main_second <- merge(st[st$region == "main_orf", ], st[st$region == "second_orf", ], "transcript_id",
                     suffixes = c("_main", "_second"))
log_msg("region statistics: ", length(unique(st$transcript_id)), " transcripts; main+second pairs: ", nrow(main_second))
ref_transcripts <- main_second %>% filter(!is.na(mean_coverage_main)) %>%
  slice_max(mean_coverage_main, prop = 0.25, with_ties = FALSE) %>% pull(transcript_id)
writeLines(ref_transcripts, file.path(out, "cai_reference_transcripts.txt"))
log_msg("CAI reference set: ", length(ref_transcripts), " transcripts")

get_region_seqs <- function(df, region_name) {
  x <- df %>% filter(region == region_name) %>% distinct(transcript_id, .keep_all = TRUE) %>%
    dplyr::select(transcript_id, rna_seq)
  seqs <- toupper(gsub("U", "T", x$rna_seq))
  ok <- nchar(seqs) %% 3 == 0 & !grepl("[^ACGT]", seqs)
  setNames(seqs[ok], x$transcript_id[ok])
}
cf_main   <- count_codons(get_region_seqs(tab, "main_orf"))
cf_second <- count_codons(get_region_seqs(tab, "second_orf"))
rscu_ref  <- est_rscu(cf_main[rownames(cf_main) %in% ref_transcripts, , drop = FALSE])
cai_long <- bind_rows(
  tibble(transcript_id = rownames(cf_main),   region = "main_orf",   CAI = as.numeric(get_cai(cf_main, rscu_ref))),
  tibble(transcript_id = rownames(cf_second), region = "second_orf", CAI = as.numeric(get_cai(cf_second, rscu_ref))))
tab <- tab %>% left_join(cai_long, by = c("transcript_id", "region"))

# ---- pivot to one row per gene (original l. 663-674, 748-769) ---------------------
new_table <- tab[, c("gene_ID", "transcript_id", "Jungreis_detected")]
for (metric_var in c("gc_content", "gc_content_no3", "GC3", "CAI", "protein_seq_hydrophobosity",
                     "length_rna_seq", "length_protein_seq")) {
  temp <- as.data.frame(acast(tab, gene_ID ~ region, value.var = metric_var, fill = NA))
  temp$gene_ID <- rownames(temp)
  colnames(temp) <- c(paste0(metric_var, "_main"), paste0(metric_var, "_second"), "gene_ID")
  new_table <- merge(new_table, temp, "gene_ID", all.x = TRUE)
}
colnames(new_table) <- c("gene_ID", "transcript_id", "Jungreis_detected",
                         "gc_main", "gc_second", "gc_content_no3_main", "gc_content_no3_second",
                         "GC3_main", "GC3_second", "CAI_main", "CAI_second",
                         "protein_seq_hydrophobosity_main", "protein_seq_hydrophobosity_second",
                         "length_main_orf", "length_second_orf", "length_protein_seq_main", "length_protein_seq_second")
new_table$GC3_main   <- as.numeric(unlist(new_table$GC3_main))
new_table$GC3_second <- as.numeric(unlist(new_table$GC3_second))
new_table <- new_table[!duplicated(new_table$gene_ID), ]
new_table$CAI_main   <- unlist(new_table$CAI_main)
new_table$CAI_second <- unlist(new_table$CAI_second)
write.table(new_table, file.path(out, "info_about_metrics_codon_usage.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
log_msg("written: ", nrow(new_table), " genes -> ", out)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
