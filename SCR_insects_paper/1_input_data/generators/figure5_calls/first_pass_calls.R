#!/usr/bin/env Rscript
# First pass of the per-sample SCR calls (thresholds learnt from conserved SCR genes as a function of extension FPKM).
# Assembled from two scripts of the working project, calculation unchanged, plots left out:
#   - release/SCR_figures_RStudio/Figure5.Rmd, commit 0b26674 (2026-12-10), chunks p1-genes ... p2-samples and p3-save: the code that
#     wrote fig5_objects_for_supplementary.rds (later versions of the notebook no longer write it);
#   - workflow/analysis/fig5_scr_calls/fig5_stage6_tier_filter/upstream_save_prefilter.R (stage 6): the same code with 20 more genes,
#     whose rows are added to the matrix while the thresholds stay fitted on the original gene set.
# Usage: first_pass_calls.R <up_inputs> <candidate table> <libraries to exclude> <file with extra gene IDs, or none> <out_dir>
#   none : out_dir/fig5_objects_for_supplementary.rds, c_full_orig928.rds, matirx_for_heatmap_8_and_more_version2.tsv
#   file : out_dir/c_full_prefilter.rds
suppressPackageStartupMessages({ library(dplyr); library(reshape2); library(mgcv) })
a <- commandArgs(TRUE); stopifnot(length(a) == 5); UP <- a[1]; OUT <- a[5]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FIG5_TB <- c(12, 9, 6); EXCLUDE_LIBS <- strsplit(a[3], ",")[[1]]; EXTRA <- if (a[4] == "none") character(0) else readLines(a[4])
# ---- genes: score >= 9 (tiers 1-2), + kel, + the extra genes ----
flybase_scr_genes_converted_to_old_version <- read.delim(file.path(UP, "flybase_scr_genes_converted_to_old_version.tsv"))
ML_data <- read.delim(a[2], stringsAsFactors = FALSE)
gene_id <- "FBgn0001301"
selected_genes <- ML_data[ML_data$final_score >= FIG5_TB[2], "gene_ID"]
ORIG_SEL <- selected_genes; selected_genes <- union(selected_genes, EXTRA)          # stage 6: add evidence genes (rows only)
transcript_orig <- ML_data[ML_data$gene_ID %in% c(ORIG_SEL, if (!length(EXTRA)) gene_id), "transcript_id"]   # without extra genes: no restriction, as in the notebook
if (!(gene_id %in% selected_genes)) selected_genes <- c(selected_genes, gene_id)
transcript_to_be_selected <- ML_data[ML_data$gene_ID %in% selected_genes, "transcript_id"]
# ---- libraries and CDS FPKM ----
FPKM_not_log_ribo <- read.csv(file.path(UP, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"), sep = "")
samples_to_be_selected <- na.omit(unique(as.character(FPKM_not_log_ribo[!(FPKM_not_log_ribo$Custom.file.name %in% EXCLUDE_LIBS), ]$Custom.file.name)))
FPKM_not_log_ribo_selected_for_heatmap <- FPKM_not_log_ribo[FPKM_not_log_ribo$transcript_id %in% transcript_to_be_selected &
                                                              FPKM_not_log_ribo$Custom.file.name %in% samples_to_be_selected, ]
FPKM_not_log_ribo_selected_for_heatmap$expression <- as.numeric(FPKM_not_log_ribo_selected_for_heatmap$expression)
main_orf <- FPKM_not_log_ribo_selected_for_heatmap[FPKM_not_log_ribo_selected_for_heatmap$orf == "main_orf", c("transcript_id", "expression", "Custom.file.name")]
colnames(main_orf) <- c("transcript_id", "expression_main_orf", "Custom.file.name")
# ---- extension metrics ----
df <- read.csv(file.path(UP, "FPKM_not_log_ribo_plastid.tsv"), sep = "", stringsAsFactors = FALSE)
df <- df[df$transcript_id %in% transcript_to_be_selected & df$Custom.file.name %in% samples_to_be_selected, ]
df$jungreis_detected <- df$gene_ID %in% flybase_scr_genes_converted_to_old_version$primary_old
# ---- thresholds as a function of extension FPKM (10 classes, 5 % / 95 % quantiles, GAM) ----
df_filt <- df[df$expression >= 0.1 & df$RT_rate < 2 &
                df$first_quartile_of_the_length >= df$index_of_first_nonzero &
                df$index_of_last_nonzero >= df$last_quartile_of_the_length & df$jungreis_detected == TRUE & df$transcript_id %in% transcript_orig, ]
df_filt <- df_filt[rowSums(is.na(df_filt)) != ncol(df_filt), ]
df_filt$expr_bin <- cut(df_filt$expression, breaks = quantile(df_filt$expression, probs = seq(0, 1, length.out = 11), na.rm = TRUE), include.lowest = TRUE)
band <- df_filt %>% filter(jungreis_detected == TRUE) %>% group_by(expr_bin) %>%
  summarise(expr_mid = median(expression), RT_min = quantile(RT_rate, 0.05), RT_max = quantile(RT_rate, 0.95),
            percetage_min = quantile(percentage_of_non_zero_bp, 0.05), percetage_max = quantile(percentage_of_non_zero_bp, 0.95),
            dropoff_min = quantile(drop_off, 0.05), dropoff_max = quantile(drop_off, 0.95), n = n()) %>%
  filter(n >= 5)
fit_RTmin <- gam(RT_min ~ s(expr_mid, k = 6), data = band)
fit_RTmax <- gam(RT_max ~ s(expr_mid, k = 6), data = band)
fit_percetagemin <- gam(percetage_min ~ s(expr_mid, k = 6), data = band)
fit_dropoff_max <- gam(dropoff_max ~ s(expr_mid, k = 6), data = band)
# ---- calls ----
df$RT_min_learned <- predict(fit_RTmin, newdata = list(expr_mid = df$expression))
df$RT_max_learned <- predict(fit_RTmax, newdata = list(expr_mid = df$expression))
df$percetagemin_learned <- predict(fit_percetagemin, newdata = list(expr_mid = df$expression))
df$RT_dropoff_max <- predict(fit_dropoff_max, newdata = list(expr_mid = df$expression))
df$is_readthrough_in_sample <-
  (df$RT_rate >= df$RT_min_learned) & (df$RT_rate <= df$RT_max_learned) &
  (df$percentage_of_non_zero_bp >= df$percetagemin_learned) & (df$drop_off <= df$RT_dropoff_max) &
  (df$expression >= 0.1) & (df$first_quartile_of_the_length >= df$index_of_first_nonzero) &
  (df$index_of_last_nonzero >= df$last_quartile_of_the_length)
# ---- gene x library matrix: 10 = SCR and CDS FPKM >= 10; 2 = CDS FPKM >= 10, no SCR; 1 = CDS FPKM < 10 ----
h <- merge(df, main_orf, c("transcript_id", "Custom.file.name"))
h$is_readthrough_in_sample_num <- as.integer(as.logical(h$is_readthrough_in_sample))
h <- h %>% mutate(expression_SCR = case_when(is_readthrough_in_sample_num == 1 & expression_main_orf >= 10 ~ 10,
                                             is_readthrough_in_sample_num != 1 & expression_main_orf >= 10 ~ 2, TRUE ~ 1))
c <- acast(h, cds_id ~ Custom.file.name, function(x) { sort(as.character(x))[1] }, value.var = "expression_SCR", fill = "1")
class(c) <- "numeric"
if (length(EXTRA)) { saveRDS(c, file.path(OUT, "c_full_prefilter.rds")); cat("matrix with the extra genes:", dim(c), "\n"); quit(save = "no") }
saveRDS(c, file.path(OUT, "c_full_orig928.rds"))
c <- c[rowSums(c == 10) > 1, ]                         # genes with SCR in at least 2 libraries
write.table(c, file.path(OUT, "matirx_for_heatmap_8_and_more_version2.tsv"))
# ---- sample annotation ----
metadata_table <- read.delim(file.path(UP, "metadata_table_percentage_mapped_reads.tsv"))
metadata_table_ribo <- metadata_table[metadata_table$Library.type == "ribo", ]
metadata_table_ribo <- metadata_table_ribo[match(colnames(c), metadata_table_ribo$Custom.file.name), ]
metadata_table_ribo$Sample_category <- gsub(" ", "_", metadata_table_ribo$Sample_category)
metadata_table_ribo <- metadata_table_ribo %>% mutate(nuclease = case_when(
  Project_name %in% c("Dunn2013", "Luo2018", "Zhang2018", "Jang2021") ~ "MNase", Project_name %in% c("Chen2017") ~ "T1", TRUE ~ "RNAseI"))
my_sample_col <- as.data.frame(metadata_table_ribo[, c("Sample_category", "nuclease")]); row.names(my_sample_col) <- colnames(c)
saveRDS(list(c = c, my_sample_col = my_sample_col, df_calls = df, df_filt = df_filt, band = band), file.path(OUT, "fig5_objects_for_supplementary.rds"))
cat("genes x libraries:", nrow(readRDS(file.path(OUT, "c_full_orig928.rds"))), "x", ncol(c), "| with SCR in >= 2 libraries:", nrow(c), "| rows of df_calls:", nrow(df), "\n")
