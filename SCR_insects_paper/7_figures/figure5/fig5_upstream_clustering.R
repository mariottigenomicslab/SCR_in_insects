# bioRxiv v1 Figure 5 upstream: per-sample SCR calls, gene/sample matrix, Ward clustering, cluster table and annotations
# (+ Supp. Fig. S35 SCR-rate heatmap). Writes matirx_for_heatmap_8_and_more_version2.tsv, row_/col_annotation_8_and_more_version2.tsv,
# cluster_table_new_version.csv (+ PDFs) to the working directory.
# FAITHFUL EXTRACT of R/Readthrough_project/hetmap_and_bootstrap.Rmd (2026-06-04; md5 3771b7a8c7213335c2017bba1ffe23f3),
# chunk 1 (lines 16-306) + chunks 3-4 (lines 1232-2055, 2060-2608), run in this order in the author's interactive session.
# Changes (no scientific change): (1) package header below (the notebook relied on packages attached in the interactive
# session); (2) input paths -> UP_DIR / REF_DIR; (3) unused library(vegan) commented out; (4) dead non_rt line commented out;
# (5) session objects re-created: flybase_scr_genes_converted_to_old_version (file), universe (GO background);
# (6) clusters_rev (plot order only); (7) conserved annotation = updated SCR set (see below); (8) chunk-3 re-read of the
# plastid table disabled. Changes 7-8 reconstruct the published state; evidence in docs/OPEN_QUESTIONS.md (OQ60). Run via workflow/figures/run_fig5_v1.sh.
FIG5_TB <- as.numeric(strsplit(Sys.getenv("FIG5_TIER_BOUNDARIES", "12,8,4"), ",")[[1]]); stopifnot(length(FIG5_TB) == 3)   # tier boundaries (default = published 12/8/4; V05: 12,9,6)
# number of gene clusters (heatmap rows) and sample groups (columns); defaults = published 8 and 5 (user 2026-12-04: option 7 / 4)
FIG5_K_GENES <- as.integer(Sys.getenv("FIG5_K_GENES", "8")); FIG5_K_SAMPLES <- as.integer(Sys.getenv("FIG5_K_SAMPLES", "5"))
args <- commandArgs(trailingOnly = TRUE)
UP_DIR  <- if (length(args) >= 1) args[1] else "../../../../data/inputs/fig5_upstream"
REF_DIR <- if (length(args) >= 2) args[2] else "../../../../data/reference_outputs"
# optional 3rd argument (assessment runs only): comma-separated libraries to exclude at the sample-selection step;
# default = the published list (Rmd l. 105/398 literal, replaced by EXCLUDE_LIBS). Not a change of the published behaviour.
EXCLUDE_LIBS <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else
  c("s2_wt_harr30", "s2_wt_ribo", "png_egg_CHX_RPF", "activated_egg_noCHX_RPF", "mature_oocyte_noCHX_RPF")
suppressPackageStartupMessages({
  # Bioconductor packages first so that dplyr::select is not masked by AnnotationDbi::select
  library(clusterProfiler); library(org.Dm.eg.db)
  library(dplyr); library(tidyr); library(ggplot2); library(stringr)
  library(ComplexHeatmap); library(circlize); library(purrr); library(ggh4x); library(ggridges)  # purrr, ggh4x: used, attached in the original session
})
# change 5: objects the notebook took from other scripts run in the same interactive session
# FlyBase/Jungreis SCR gene list, as read by ML_final_version_very_final.R (line 9):
flybase_scr_genes_converted_to_old_version <- read.delim(file.path(UP_DIR, "flybase_scr_genes_converted_to_old_version.tsv"))
# ---- notebook code below ----
# ---- chunk 1 (Rmd lines 16-306): expression-dependent GAM thresholds -> per-sample SCR calls (is_readthrough_in_sample) ----


three_models_joint_Jungreis_with_col_names_version2 <- read.delim(file.path(REF_DIR, "three_models_joint_Jungreis_with_col_names_version5.tsv"), stringsAsFactors=FALSE)


tier1_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[1], ]$transcript_id)
tier2_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[2] &three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[1] , ]$transcript_id)
tier3_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[3] &three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[2] , ]$transcript_id)
tier4_rt = unique(three_models_joint_Jungreis_with_col_names_version2[ three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[3] , ]$transcript_id)



# non_rt = setdiff(all_tids, union(tier1_rt, union(tier2_rt, union(tier3_rt, union(tier4_rt , ultra_stop_tids )))))


three_models_joint_Jungreis_with_col_names_version2 <- 
  read.delim(file.path(REF_DIR, "three_models_joint_Jungreis_with_col_names_version5.tsv"), stringsAsFactors = FALSE) %>%
  mutate(
    tier_group = case_when(
      final_score >= FIG5_TB[1] ~ "tier1",
      final_score >= FIG5_TB[2]  ~ "tier2",
      final_score >= FIG5_TB[3]  ~ "tier3",
      TRUE              ~ "tier4"
    )
  )




ML_data = three_models_joint_Jungreis_with_col_names_version2
gene_id = "FBgn0001301"

symbol = ML_data[ML_data$gene_ID == gene_id, "symbol"]

transcript_id = ML_data[ML_data$gene_ID == gene_id, "transcript_id"]




#save table_for_stretching_plot

table_for_stretching_plot <- read.delim(file.path(UP_DIR, "table_for_stretching_plot.tsv"), stringsAsFactors=FALSE)





#selected_genes = ML_data[ML_data$final_score > 10 | ML_data$Jungreis_predicted == TRUE, "gene_ID"]

# = unique(c(as.character(per_sample_plus_average_selected$gene_ID), ML_data[ML_data$final_score > 10 | ML_data$Jungreis_predicted == TRUE, "gene_ID"]))

#from July 2024
selected_genes = ML_data[ML_data$final_score >=FIG5_TB[2]  , "gene_ID"] #old version


if (gene_id %in% selected_genes){
  print("gene is selected")}else{
    print("gene is not selected. I added it manually")
    selected_genes = c(selected_genes, gene_id)
  }

transcript_to_be_selected =  ML_data[ML_data$gene_ID %in% selected_genes, "transcript_id"]

#transcript_to_be_selected <- per_sample_plus_average_selected$transcript_id

#heatmap construction
####################################################################################################33

library(reshape2)


FPKM_not_log_ribo <- read.csv(file.path(UP_DIR, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"), sep="")


if (gene_id %in% FPKM_not_log_ribo$gene_ID){
  print("I have fpkm information for this gene")}else{
    raise("I do not have fpkm information for this gene")
  }

#duplicated samples
samples_to_be_selected <- na.omit(unique(as.character(FPKM_not_log_ribo[!(FPKM_not_log_ribo$Custom.file.name %in% EXCLUDE_LIBS) ,]$Custom.file.name)))

FPKM_not_log_ribo_selected_for_heatmap <- FPKM_not_log_ribo[FPKM_not_log_ribo$transcript_id %in% transcript_to_be_selected & FPKM_not_log_ribo$Custom.file.name %in% samples_to_be_selected  , ]

#length(unique(FPKM_not_log_ribo_selected_for_heatmap$transcript_id))

FPKM_not_log_ribo_selected_for_heatmap$expression <- as.numeric(FPKM_not_log_ribo_selected_for_heatmap$expression)

FPKM_not_log_ribo_selected_for_heatmap_main_orf <- FPKM_not_log_ribo_selected_for_heatmap[FPKM_not_log_ribo_selected_for_heatmap$orf == "main_orf", c("transcript_id", "expression", "Custom.file.name")]
colnames(FPKM_not_log_ribo_selected_for_heatmap_main_orf) <- c("transcript_id", "expression_main_orf", "Custom.file.name")

FPKM_not_log_ribo_plastid <- read.csv(file.path(UP_DIR, "FPKM_not_log_ribo_plastid.tsv"), sep="", stringsAsFactors=FALSE)

FPKM_not_log_ribo_plastid <- FPKM_not_log_ribo_plastid [FPKM_not_log_ribo_plastid $transcript_id %in% transcript_to_be_selected & FPKM_not_log_ribo_plastid $Custom.file.name %in% samples_to_be_selected  , ]

#length(unique(FPKM_not_log_ribo_plastid $transcript_id))
#for Ireland
# FPKM_not_log_ribo_plastid$is_readthrough_in_sample = FPKM_not_log_ribo_plastid$RT_rate > 0.0005 & 
#   FPKM_not_log_ribo_plastid$RT_rate < 1 & FPKM_not_log_ribo_plastid$drop_off < 0.9 & FPKM_not_log_ribo_plastid$expression > 0.1 & 
#   FPKM_not_log_ribo_plastid$first_quartile_of_the_length >= FPKM_not_log_ribo_plastid$index_of_first_nonzero & FPKM_not_log_ribo_plastid$index_of_last_nonzero >= FPKM_not_log_ribo_plastid$last_quartile_of_the_length &  FPKM_not_log_ribo_plastid$percentage_of_non_zero_bp > 0.1

#new gene set
FPKM_not_log_ribo_plastid$jungreis_detected = FPKM_not_log_ribo_plastid$gene_ID %in% flybase_scr_genes_converted_to_old_version$primary_old


df <- FPKM_not_log_ribo_plastid

df_filt <- df[df$expression>=0.1 & df$RT_rate<2 &
              df$first_quartile_of_the_length >= df$index_of_first_nonzero &
              df$index_of_last_nonzero >= df$last_quartile_of_the_length & df$jungreis_detected == TRUE, ]
df_filt <- df_filt[rowSums(is.na(df_filt)) != ncol(df_filt), ]


df_filt$expr_bin <- cut(
  df_filt$expression,
  breaks = quantile(df_filt$expression,
                    probs = seq(0, 1, length.out = 11),   # 10 bins
                    na.rm = TRUE),
  include.lowest = TRUE
)

band <- df_filt %>%
  filter(jungreis_detected == TRUE) %>%
  group_by(expr_bin) %>%
  summarise(
    expr_mid = median(expression),
    RT_min = quantile(RT_rate, 0.05),
    RT_max = quantile(RT_rate, 0.95),
   percetage_min = quantile(percentage_of_non_zero_bp, 0.05),
    percetage_max = quantile(percentage_of_non_zero_bp, 0.95),
      dropoff_min = quantile(drop_off, 0.05),
    dropoff_max = quantile(drop_off, 0.95),
    n = n()
  ) %>%
  filter(n >= 5)



library(mgcv)

fit_RTmin <- gam(RT_min ~ s(expr_mid, k=6), data=band)
fit_RTmax <- gam(RT_max ~ s(expr_mid, k=6), data=band)
fit_percetagemin <- gam(percetage_min ~ s(expr_mid, k=6), data=band)
fit_dropoff_max <- gam(dropoff_max ~ s(expr_mid, k=6), data=band)


df$RT_min_learned <- predict(fit_RTmin, newdata = list(expr_mid = df$expression))
df$RT_max_learned <- predict(fit_RTmax, newdata = list(expr_mid = df$expression))
df$percetagemin_learned <- predict(fit_percetagemin, newdata = list(expr_mid = df$expression))
df$RT_dropoff_max <- predict(fit_dropoff_max, newdata = list(expr_mid = df$expression))


df$is_readthrough_in_sample =
  (df$RT_rate >= df$RT_min_learned) &
  (df$RT_rate <= df$RT_max_learned) &
  (df$percentage_of_non_zero_bp >= df$percetagemin_learned) &
  (df$drop_off <= df$RT_dropoff_max) &
  (df$expression >= 0.1) &
  (df$first_quartile_of_the_length >= df$index_of_first_nonzero) &
  (df$index_of_last_nonzero >= df$last_quartile_of_the_length)



FPKM_not_log_ribo_plastid = df
#from July
# FPKM_not_log_ribo_plastid$is_readthrough_in_sample =   FPKM_not_log_ribo_plastid$RT_rate > 0.005 & 
#   FPKM_not_log_ribo_plastid$RT_rate < 1.2 & FPKM_not_log_ribo_plastid$expression > 0.1 & 
#   FPKM_not_log_ribo_plastid$first_quartile_of_the_length >= FPKM_not_log_ribo_plastid$index_of_first_nonzero & FPKM_not_log_ribo_plastid$index_of_last_nonzero >= FPKM_not_log_ribo_plastid$last_quartile_of_the_length &  
#   FPKM_not_log_ribo_plastid$percentage_of_non_zero_bp > 0.05

# FPKM_not_log_ribo_plastid$is_readthrough_in_sample = FPKM_not_log_ribo_plastid$RT_rate > 0.005 & 
#   FPKM_not_log_ribo_plastid$RT_rate < 1 & FPKM_not_log_ribo_plastid$drop_off < 0.7 & FPKM_not_log_ribo_plastid$expression > 0.2 & 
#   FPKM_not_log_ribo_plastid$length > 15 & FPKM_not_log_ribo_plastid$first_quartile_of_the_length >= FPKM_not_log_ribo_plastid$index_of_first_nonzero & FPKM_not_log_ribo_plastid$index_of_last_nonzero >= FPKM_not_log_ribo_plastid$last_quartile_of_the_length &  FPKM_not_log_ribo_plastid$percentage_of_non_zero_bp > 0.1
# 
# 


# FPKM_not_log_ribo_plastid$is_readthrough_in_sample = FPKM_not_log_ribo_plastid$RT_rate > 0.0005 & 
#   FPKM_not_log_ribo_plastid$RT_rate < 1 & FPKM_not_log_ribo_plastid$drop_off < 0.9 & FPKM_not_log_ribo_plastid$expression > 0.1 & 
#   FPKM_not_log_ribo_plastid$length > 15 & FPKM_not_log_ribo_plastid$first_quartile_of_the_length >= FPKM_not_log_ribo_plastid$index_of_first_nonzero & FPKM_not_log_ribo_plastid$index_of_last_nonzero >= FPKM_not_log_ribo_plastid$last_quartile_of_the_length &  FPKM_not_log_ribo_plastid$percentage_of_non_zero_bp > 0.1
# # 


final_data_for_heatmap <- FPKM_not_log_ribo_plastid
#final_data_for_heatmap <- read.csv(file.path(UP_DIR, "final_data_for_heatmap_selected_weak_selection.tsv"), sep="")



final_data_for_heatmap_ <- merge(final_data_for_heatmap, FPKM_not_log_ribo_selected_for_heatmap_main_orf, c("transcript_id","Custom.file.name"))

final_data_for_heatmap__ <- final_data_for_heatmap_ %>% group_by(transcript_id) %>% summarise(mean_main_orf = mean(expression_main_orf), sd_main_orf = sd(expression_main_orf))

final_data_for_heatmap_ <- merge(final_data_for_heatmap_, final_data_for_heatmap__, "transcript_id")
final_data_for_heatmap_

final_data_for_heatmap_ <-final_data_for_heatmap_ %>% mutate(z_score = (expression_main_orf - mean_main_orf)/sd_main_orf)



final_data_for_heatmap <- final_data_for_heatmap_

# final_data_for_heatmap <- final_data_for_heatmap %>% 
# group_by(transcript_id, Custom.file.name) %>% mutate(is_readthrough_in_sample_num = case_when(is_readthrough_in_sample == TRUE ~ 1, 
#            is_readthrough_in_sample == FALSE ~ 0.2))


final_data_for_heatmap$is_readthrough_in_sample_num <- as.integer(as.logical(final_data_for_heatmap$is_readthrough_in_sample))

# final_data_for_heatmap <- final_data_for_heatmap %>% mutate(expression_SCR = case_when(is_readthrough_in_sample_num == 1 & z_score >= 1 ~ 4,
#                                                                                        is_readthrough_in_sample_num !=1 & z_score >= 1 ~ 3,
#                                                                                        is_readthrough_in_sample_num == 1 & z_score < 1 ~ 2,
#                                                                                        is_readthrough_in_sample_num !=1 & z_score < 1 ~ 1))

final_data_for_heatmap <- final_data_for_heatmap %>% mutate(expression_SCR = case_when(is_readthrough_in_sample_num == 1 & expression_main_orf >= 10 ~ 10,
                                                                                       is_readthrough_in_sample_num !=1 & expression_main_orf >= 10 ~ 2,
                                                                                       TRUE ~ 1))



df_plot <- final_data_for_heatmap %>%
  mutate(
    log_expr = log10(expression_main_orf + 1e-6),
    group = case_when(
      jungreis_detected == TRUE & is_readthrough_in_sample_num == 1 ~ "Conserved & detected",
      jungreis_detected == FALSE & is_readthrough_in_sample_num == 1 ~ "non conserved & detected",
      jungreis_detected == TRUE & is_readthrough_in_sample_num == 0 ~ "Conserved & non detected",
      jungreis_detected == FALSE & is_readthrough_in_sample_num == 0 ~ "non conserved & nondetected",
      TRUE ~ "No SCR"
    )
  )

scale_factor <- 0.8

ggplot(df_plot, aes(x = log_expr, color = group, fill = group)) +
  
  # density (left axis)
  geom_density(alpha = 0.3, linewidth = 1) +
  
  # ECDF (rescaled)
  stat_ecdf(aes(y = after_stat(y * scale_factor)), 
            linewidth = 1.2, linetype = "solid") +
  
  geom_vline(xintercept = log10(10), linetype = "dashed", color = "black") +
  
  scale_y_continuous(
    name = "Density",
    sec.axis = sec_axis(~ . / scale_factor, name = "ECDF")
  ) +
  
  coord_cartesian(xlim = c(-3, 3)) +
  theme_classic(base_size = 16) +
  labs(
    x = "log10(Main ORF expression)",
    color = "",
    fill = ""
  )

df_plot$group = factor(df_plot$group, levels = c("Conserved & non detected", "Conserved & detected",
                                                 "non conserved & nondetected", "non conserved & detected"))

p_ridge <- ggplot(df_plot, aes(x = log_expr, y = group, fill = group)) +
  geom_density_ridges(alpha = 0.6, scale = 1.2, color = "black") +
  geom_vline(xintercept = log10(10), linetype = "dashed", color = "darkred", size = 2) +
  labs(x = NULL, y = NULL, fill = NULL) +
  coord_cartesian(xlim = c(-3,3))+
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ) +  scale_fill_manual(values = c("#b9ddb1", "#1d700f", "grey", "grey20"))

p_ecdf <- ggplot(df_plot, aes(x = log_expr, color = group)) +
  stat_ecdf(linewidth = 1.2) +
  geom_vline(xintercept = log10(10), linetype = "dashed", color = "darkred", size = 2) +
  theme_classic(base_size = 16) +
  labs(
    x = "log10(Canonical ORF)",
    y = "ECDF",
    color = NULL
  ) +
  coord_cartesian(xlim = c(-3,3)) + 
theme(
    legend.position = "none",
  ) +  scale_color_manual(values = c("#b9ddb1", "#1d700f", "grey", "grey20"))

final_plot = p_ridge | p_ecdf


ggsave("thresholds_for_signle_sample_SCR expression.pdf", final_plot, width = 6, height = 4)

# ---- chunks 3-4 ----


three_models_joint_Jungreis_with_col_names_version2 <- read.delim(file.path(REF_DIR, "three_models_joint_Jungreis_with_col_names_version5.tsv"), stringsAsFactors=FALSE)


tier1_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[1], ]$transcript_id)
tier2_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[2] &three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[1] , ]$transcript_id)
tier3_rt = unique(three_models_joint_Jungreis_with_col_names_version2[three_models_joint_Jungreis_with_col_names_version2$final_score >= FIG5_TB[3] &three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[2] , ]$transcript_id)
tier4_rt = unique(three_models_joint_Jungreis_with_col_names_version2[ three_models_joint_Jungreis_with_col_names_version2$final_score < FIG5_TB[3] , ]$transcript_id)



# change 4: dead code (non_rt never used; all_tids/ultra_stop_tids come from final_paper_figures.Rmd in the same session)
# non_rt = setdiff(all_tids, union(tier1_rt, union(tier2_rt, union(tier3_rt, union(tier4_rt , ultra_stop_tids )))))


three_models_joint_Jungreis_with_col_names_version2 <- 
  read.delim(file.path(REF_DIR, "three_models_joint_Jungreis_with_col_names_version5.tsv"), stringsAsFactors = FALSE) %>%
  mutate(
    tier_group = case_when(
      final_score >= FIG5_TB[1] ~ "tier1",
      final_score >= FIG5_TB[2]  ~ "tier2",
      final_score >= FIG5_TB[3]  ~ "tier3",
      TRUE              ~ "tier4"
    )
  )




ML_data = three_models_joint_Jungreis_with_col_names_version2
gene_id = "FBgn0001301"

symbol = ML_data[ML_data$gene_ID == gene_id, "symbol"]

transcript_id = ML_data[ML_data$gene_ID == gene_id, "transcript_id"]




#save table_for_stretching_plot

table_for_stretching_plot <- read.delim(file.path(UP_DIR, "table_for_stretching_plot.tsv"), stringsAsFactors=FALSE)





#selected_genes = ML_data[ML_data$final_score > 10 | ML_data$Jungreis_predicted == TRUE, "gene_ID"]

# = unique(c(as.character(per_sample_plus_average_selected$gene_ID), ML_data[ML_data$final_score > 10 | ML_data$Jungreis_predicted == TRUE, "gene_ID"]))

#from July 2024
selected_genes = ML_data[ML_data$final_score >=FIG5_TB[2]  , "gene_ID"] #old version


if (gene_id %in% selected_genes){
  print("gene is selected")}else{
    print("gene is not selected. I added it manually")
    selected_genes = c(selected_genes, gene_id)
  }

transcript_to_be_selected =  ML_data[ML_data$gene_ID %in% selected_genes, "transcript_id"]

#transcript_to_be_selected <- per_sample_plus_average_selected$transcript_id

#heatmap construction
####################################################################################################33

library(reshape2)


FPKM_not_log_ribo <- read.csv(file.path(UP_DIR, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"), sep="")


if (gene_id %in% FPKM_not_log_ribo$gene_ID){
  print("I have fpkm information for this gene")}else{
    raise("I do not have fpkm information for this gene")
  }

#duplicated samples
samples_to_be_selected <- na.omit(unique(as.character(FPKM_not_log_ribo[!(FPKM_not_log_ribo$Custom.file.name %in% EXCLUDE_LIBS) ,]$Custom.file.name)))

FPKM_not_log_ribo_selected_for_heatmap <- FPKM_not_log_ribo[FPKM_not_log_ribo$transcript_id %in% transcript_to_be_selected & FPKM_not_log_ribo$Custom.file.name %in% samples_to_be_selected  , ]

#length(unique(FPKM_not_log_ribo_selected_for_heatmap$transcript_id))

FPKM_not_log_ribo_selected_for_heatmap$expression <- as.numeric(FPKM_not_log_ribo_selected_for_heatmap$expression)

FPKM_not_log_ribo_selected_for_heatmap_main_orf <- FPKM_not_log_ribo_selected_for_heatmap[FPKM_not_log_ribo_selected_for_heatmap$orf == "main_orf", c("transcript_id", "expression", "Custom.file.name")]
colnames(FPKM_not_log_ribo_selected_for_heatmap_main_orf) <- c("transcript_id", "expression_main_orf", "Custom.file.name")

# change 8: re-read disabled so that the per-sample SCR calls of chunk 1 are kept (chunk 3 has no active SCR call;
# reconstruction validated: matrix and cluster table byte-identical to the originals)
# FPKM_not_log_ribo_plastid <- read.csv(file.path(UP_DIR, "FPKM_not_log_ribo_plastid.tsv"), sep="", stringsAsFactors=FALSE)

FPKM_not_log_ribo_plastid <- FPKM_not_log_ribo_plastid [FPKM_not_log_ribo_plastid $transcript_id %in% transcript_to_be_selected & FPKM_not_log_ribo_plastid $Custom.file.name %in% samples_to_be_selected  , ]

#length(unique(FPKM_not_log_ribo_plastid $transcript_id))
#for Ireland
# FPKM_not_log_ribo_plastid$is_readthrough_in_sample = FPKM_not_log_ribo_plastid$RT_rate > 0.0005 & 
#   FPKM_not_log_ribo_plastid$RT_rate < 1 & FPKM_not_log_ribo_plastid$drop_off < 0.9 & FPKM_not_log_ribo_plastid$expression > 0.1 & 
#   FPKM_not_log_ribo_plastid$first_quartile_of_the_length >= FPKM_not_log_ribo_plastid$index_of_first_nonzero & FPKM_not_log_ribo_plastid$index_of_last_nonzero >= FPKM_not_log_ribo_plastid$last_quartile_of_the_length &  FPKM_not_log_ribo_plastid$percentage_of_non_zero_bp > 0.1

#new gene set
FPKM_not_log_ribo_plastid$jungreis_detected = FPKM_not_log_ribo_plastid$gene_ID %in% flybase_scr_genes_converted_to_old_version$primary_old




df <- FPKM_not_log_ribo_plastid

df =  merge(df, 
FPKM_not_log_ribo_selected_for_heatmap_main_orf, c("transcript_id", "Custom.file.name"), all.x = TRUE)


df_filt <- df[df$expression>=0.1 & df$RT_rate<2 &
              df$first_quartile_of_the_length >= df$index_of_first_nonzero &
              df$index_of_last_nonzero >= df$last_quartile_of_the_length & df$jungreis_detected == TRUE, ]
df_filt <- df_filt[rowSums(is.na(df_filt)) != ncol(df_filt), ]


df_filt$expr_bin <- cut(
  df_filt$expression,
  breaks = quantile(df_filt$expression_main_orf,
                    probs = seq(0, 1, length.out = 21),   # 10 bins
                    na.rm = TRUE),
  include.lowest = TRUE
)

band <- df_filt %>%
  filter(jungreis_detected == TRUE) %>%
  group_by(expr_bin) %>%
  summarise(
    expr_mid = median(expression_main_orf),
    RT_min = quantile(RT_rate, 0.05),
    RT_max = quantile(RT_rate, 0.95),
   percetage_min = quantile(percentage_of_non_zero_bp, 0.05),
    percetage_max = quantile(percentage_of_non_zero_bp, 0.95),
      dropoff_min = quantile(drop_off, 0.05),
    dropoff_max = quantile(drop_off, 0.95),
    n = n()
  ) %>%
  filter(n >= 5)



library(mgcv)

fit_RTmin <- gam(RT_min ~ s(expr_mid, k=6), data=band)
fit_RTmax <- gam(RT_max ~ s(expr_mid, k=6), data=band)
fit_percetagemin <- gam(percetage_min ~ s(expr_mid, k=6), data=band)
fit_dropoff_max <- gam(dropoff_max ~ s(expr_mid, k=6), data=band)




k_values <- c(2,3,4,5,6,7,8,10)

pred_grid <- data.frame(
  expr_mid = seq(min(band$expr_mid, na.rm = TRUE),
                 max(band$expr_mid, na.rm = TRUE),
                 length.out = 300)
)

fit_and_predict <- function(response_var, data, k_values, pred_grid) {
  map_dfr(k_values, function(k_val) {
    form <- as.formula(paste0(response_var, " ~ s(expr_mid, k = ", k_val, ")"))
    fit <- gam(form, data = data)
    
    pred_grid %>%
      mutate(
        pred = predict(fit, newdata = pred_grid),
        k = paste0("k = ", k_val),
        response = response_var
      )
  })
}

pred_all <- bind_rows(
  fit_and_predict("RT_min", band, k_values, pred_grid),
  fit_and_predict("RT_max", band, k_values, pred_grid),
  fit_and_predict("percetage_min", band, k_values, pred_grid),
  fit_and_predict("dropoff_max", band, k_values, pred_grid)
)

pred_all$k <- factor(pred_all$k,
                     levels = paste0("k = ", c(2,3,4,5,6,7,8,10)))

band_long <- band %>%
  select(expr_mid, RT_min, RT_max, percetage_min, dropoff_max) %>%
  pivot_longer(
    cols = -expr_mid,
    names_to = "response",
    values_to = "value"
  )







###here this code is wrong 


final_data_for_heatmap <- FPKM_not_log_ribo_plastid
#final_data_for_heatmap <- read.csv(file.path(UP_DIR, "final_data_for_heatmap_selected_weak_selection.tsv"), sep="")



final_data_for_heatmap_ <- merge(final_data_for_heatmap, FPKM_not_log_ribo_selected_for_heatmap_main_orf, c("transcript_id","Custom.file.name"))

final_data_for_heatmap__ <- final_data_for_heatmap_ %>% group_by(transcript_id) %>% summarise(mean_main_orf = mean(expression_main_orf), sd_main_orf = sd(expression_main_orf))

final_data_for_heatmap_ <- merge(final_data_for_heatmap_, final_data_for_heatmap__, "transcript_id")
final_data_for_heatmap_

final_data_for_heatmap_ <-final_data_for_heatmap_ %>% mutate(z_score = (expression_main_orf - mean_main_orf)/sd_main_orf)



final_data_for_heatmap <- final_data_for_heatmap_

# final_data_for_heatmap <- final_data_for_heatmap %>% 
# group_by(transcript_id, Custom.file.name) %>% mutate(is_readthrough_in_sample_num = case_when(is_readthrough_in_sample == TRUE ~ 1, 
#            is_readthrough_in_sample == FALSE ~ 0.2))


final_data_for_heatmap$is_readthrough_in_sample_num <- as.integer(as.logical(final_data_for_heatmap$is_readthrough_in_sample))

# final_data_for_heatmap <- final_data_for_heatmap %>% mutate(expression_SCR = case_when(is_readthrough_in_sample_num == 1 & z_score >= 1 ~ 4,
#                                                                                        is_readthrough_in_sample_num !=1 & z_score >= 1 ~ 3,
#                                                                                        is_readthrough_in_sample_num == 1 & z_score < 1 ~ 2,
#                                                                                        is_readthrough_in_sample_num !=1 & z_score < 1 ~ 1))

final_data_for_heatmap <- final_data_for_heatmap %>% mutate(expression_SCR = case_when(is_readthrough_in_sample_num == 1 & expression_main_orf >= 10 ~ 10,
                                                                                       is_readthrough_in_sample_num !=1 & expression_main_orf >= 10 ~ 2,
                                                                                       TRUE ~ 1))





c <- acast(final_data_for_heatmap, cds_id ~ Custom.file.name, function(x) {sort(as.character(x))[1]},
           value.var = 'expression_SCR', fill = '1')

class(c) <- "numeric"

c <- c[rowSums(c == 10) > 1, ]

rownames(c)




#length(unique(final_data_for_heatmap$gene_ID))


d <- acast(final_data_for_heatmap, cds_id ~ Custom.file.name, function(x) {sort(as.character(x))[1]},
           value.var = 'is_readthrough_in_sample_num', fill = 'none')

class(d) <- "numeric"



d = d[rownames(c), ]

metadata_table <- read.delim(file.path(UP_DIR, "metadata_table_percentage_mapped_reads.tsv"))

metadata_table_ribo = metadata_table[metadata_table$Library.type == "ribo", ]

metadata_table_ribo <- metadata_table_ribo[match(colnames(c), metadata_table_ribo$Custom.file.name),]
metadata_table_ribo$Sample_category <- gsub(" ", "_", metadata_table_ribo$Sample_category)







#FPKM_not_log_ribo <- read.csv(file.path(UP_DIR, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"), sep="")



FPKM_not_log_ribo_selected_for_heatmap <- FPKM_not_log_ribo_plastid[FPKM_not_log_ribo_plastid$transcript_id %in% transcript_to_be_selected & FPKM_not_log_ribo_plastid$Custom.file.name %in% samples_to_be_selected  , ]


FPKM_not_log_ribo_selected_for_heatmap$expression <- as.numeric(FPKM_not_log_ribo_selected_for_heatmap$expression)

FPKM_not_log_ribo_selected_for_heatmap$expression <- log10(FPKM_not_log_ribo_selected_for_heatmap$expression + 1)

second_orf_FPKM_heatmap <- acast(FPKM_not_log_ribo_selected_for_heatmap[FPKM_not_log_ribo_selected_for_heatmap$orf == "second_orf",], cds_id ~ Custom.file.name, 
                                 value.var = 'expression', fill = 'none')

class(second_orf_FPKM_heatmap) <- "numeric"


second_orf_FPKM_heatmap = second_orf_FPKM_heatmap[rownames(c), ]



category_genes_Jungreis2016 <- read.delim(file.path(UP_DIR, "category_genes_Jungreis2016.tsv"), header=FALSE)
colnames(category_genes_Jungreis2016) <- c("transcript_id",  "gene_ID", "stop_codon", "15bp_before", "nt_after", "codon_after", "15bp_after")

metadata_table_ribo = metadata_table_ribo %>% mutate(nuclease = case_when(
  Project_name %in% c("Dunn2013","Luo2018","Zhang2018","Jang2021") ~ "MNase",
  Project_name %in% c("Chen2017") ~ "T1",
                                                                          TRUE ~ "RNAseI") )
my_sample_col <- metadata_table_ribo[, c("Sample_category","Project_name", "nuclease")]
row.names(my_sample_col) <- colnames(c)
my_sample_col<- as.data.frame(my_sample_col[,c(1,3)])
#colnames(my_sample_col) <- "Sample_category"
row.names(my_sample_col) <- colnames(c)



# my_sample_col_true<- as.data.frame(colnames(c))
# colnames(my_sample_col_true) <- "Custom.file.name"
# my_sample_col <- metadata_table_ribo[, c("Sample_category","Project_name","Custom.file.name")]
# my_sample_col_true = merge(my_sample_col_true, my_sample_col, "Custom.file.name", sort = FALSE)
# row.names(my_sample_col_true) <- colnames(c)
# 
# my_sample_col = my_sample_col_true



FLYBASE_SCR_gene_IDs <- read.table(file.path(UP_DIR, "FLYBASE_SCR_gene_IDs.txt"), quote="\"", comment.char="", stringsAsFactors=FALSE)






# colnames(second_orf_FPKM_heatmap)
# row.names(my_sample_col)
library(RColorBrewer)

colourCount = length(unique(metadata_table_ribo$Sample_category))
getPalette = colorRampPalette(brewer.pal(9, "Set1"))

cols = c("#D3D3D3","#48b0e8" ,  "black")

ann_colors = list(
  Sample_category = c(bodies = "#a6cee3", early_embryo = "#1f78b4", heads = "#33a02c", larvae = "#6a3d9a", late_embryo = "#ff7f00",  mid_embryo = "#b2df8a", oocyte = "#cab2d6", ovaries = "#fdbf6f",  pupae = "#ffff99", S2_cells = "#999999"),
  annotated = c(conservation_SCR = "black", non_SCR = "#D3D3D3"),
  stop_codon = c(TGA = "green", TAA = "red", TAG = "blue"),
  gene_of_interested = c(gene_of_interest = "red", not_gene_of_interest = "white"),
  thrUTR_str = c(YES = "red", NO = "white"),
  CDS_thrUTR_str = c(YES = "red", NO = "white"),
  CDS_str = c(YES = "red", NO = "white"),
  fiveCDS_str = c(YES = "red", NO = "white"),
  fiveUTR_str = c(YES = "red", NO = "white")
  
)


cluster_method_var = "ward.D2"


RT_rate_across_samples <- c

# library(vegan)  # change 3: loaded but no vegan function is used; not installed



cluster_method_var = "ward.D2"

#dd_row <- dist(d, method = "manhattan") / ncol(d)
dd_row <- dist(c, method = "euclidean")
hc_row <- hclust(dd_row, method = cluster_method_var)


dd_col <- dist(t(c), method = "euclidean")
hc_col <- hclust(dd_col, method = cluster_method_var)



non_counts_info <- read.delim(file.path(UP_DIR, "non_counts_info_about_genes.tsv"))

clusters<-cutree(hc_row, k=FIG5_K_GENES)
clusters<-as.data.frame(clusters)
clusters$cds_id <- rownames(clusters)
a<- merge(non_counts_info,clusters, "cds_id" )
a <- a[,c(2,7)]



my_gene_row <- non_counts_info[, c("transcript_id","orf","annotated")]
my_gene_row$cds_id <- rownames(my_gene_row)
my_gene_row <- merge(my_gene_row,category_genes_Jungreis2016[,c("transcript_id",  "stop_codon", "gene_ID")], "transcript_id")

# change 7 (reconstruction, Likely): the published row annotation (2026-06-04) marks the UPDATED conserved SCR set
# (Jungreis 2016 + FlyBase 2025_05 = ML positive set; = version5 Jungreis_predicted). The notebook line used the 2023 list:
# my_gene_row$annotated <- ifelse(my_gene_row$gene_ID %in% FLYBASE_SCR_gene_IDs$V1, "conservation_SCR", "non_SCR")
# which gives 241 conserved genes (871/881 labels match); the updated set gives 251 (881/881, byte-identical file).
my_gene_row$annotated <- ifelse(my_gene_row$gene_ID %in% flybase_scr_genes_converted_to_old_version$primary_old, "conservation_SCR", "non_SCR")
rownames(my_gene_row) <- my_gene_row$cds_id 

my_gene_row$gene_of_interested = ifelse(my_gene_row$gene_ID == gene_id, "gene_of_interest", "not_gene_of_interest")

# 
# my_gene_row$thrUTR_str = ifelse(my_gene_row$gene_ID %in% table_for_stretching_plot[table_for_stretching_plot$str_loc == "three_prime_utr",]$gene_ID, "YES", "NO")
# my_gene_row$CDS_thrUTR_str = ifelse(my_gene_row$gene_ID %in% table_for_stretching_plot[table_for_stretching_plot$str_loc == "three_prime_utr_CDS",]$gene_ID, "YES", "NO")
# my_gene_row$CDS_str = ifelse(my_gene_row$gene_ID %in% table_for_stretching_plot[table_for_stretching_plot$str_loc == "CDS",]$gene_ID, "YES", "NO")
# my_gene_row$fiveCDS_str = ifelse(my_gene_row$gene_ID %in% table_for_stretching_plot[table_for_stretching_plot$str_loc == "five_prime_utr_CDS",]$gene_ID, "YES", "NO")
# my_gene_row$fiveUTR_str = ifelse(my_gene_row$gene_ID %in% table_for_stretching_plot[table_for_stretching_plot$str_loc == "five_prime_utr",]$gene_ID, "YES", "NO")

#olde version
# my_gene_row = merge(my_gene_row, three_models_joint_Jungreis_with_col_names_version2[, c("gene_ID", "final_score",
#                                                                                          "Conservation.main", "seq_identity_nt.second", "seq_identity_prot.second", "length_second_orf")], "gene_ID", sort = FALSE)

#new version
my_gene_row = merge(my_gene_row, three_models_joint_Jungreis_with_col_names_version2[, c("gene_ID", "final_score",
                                                                                         "stop_codon_identity_nt.main", "seq_identity_nt.second", "seq_identity_prot.second", "length_second_orf")], "gene_ID", sort = FALSE)

a<- merge(my_gene_row,a, "transcript_id", sort = FALSE, all.y = TRUE )
rownames(a) <- a$cds_id

a <- a[a$orf == "second_orf", ]

a = a %>% mutate(score_group = case_when(gene_ID %in% ML_data[ML_data$final_score >= FIG5_TB[2], ]$gene_ID ~ "high",
                                         TRUE ~ "low"))



b<- as.data.frame(a[, c("annotated", "stop_codon" , "final_score", "gene_of_interested", "score_group")])
rownames(b) <- rownames(a)

colnames(b)[1] <- "conserved"




cols = c("#D3D3D3","#85c0fa" ,  "black")
cols = c("#D3D3D3","#48b0e8" ,  "black")

cols = c("white", "#85c0fa",  "black")

column_ha = ComplexHeatmap::HeatmapAnnotation(Sample_category = my_sample_col$Sample_category,
                                              nuclease = my_sample_col$nuclease,
                                              col =  list(Sample_category = c("bodies" = "#a6cee3", "early_embryo" = "#1f78b4", "heads" = "#33a02c", "larvae" = "#6a3d9a", "late_embryo" = "#ff7f00",  "mid_embryo" = "#b2df8a", "oocyte" = "#cab2d6", "ovaries" = "#fdbf6f",  "pupae" = "#ffff99", "S2_cells" = "#999999"),
                                                          nuclease = c("MNase" = "grey", "RNAseI" = "black", "T1" ="#cab2d6" )),  
                                              annotation_legend_param = list(Sample_category =  list( heatmap_legend_side="top", direction = "horizontal", nrow=1 ),
                                                                             nuclease =  list( heatmap_legend_side="top", direction = "horizontal", nrow=1 )), show_annotation_name = c(Sample_category = FALSE))



row_ha_one = ComplexHeatmap::HeatmapAnnotation(conserved = b$conserved ,
                                               TGA = b$stop_codon  == "TGA",
                                               TAA = b$stop_codon  == "TAA",
                                               TAG = b$stop_codon  == "TAG",
                                               score_group = b$score_group, 
                                               
                                               
                                               which = "row", col = list( conserved= c(conservation_SCR = "black", non_SCR = "white") ,
                                                                          TGA= c("TRUE" = "#3c8c45", "FALSE" = "white"),
                                                                          TAA =  c("TRUE" = "#da3d35", "FALSE" = "white"),
                                                                          TAG =  c("TRUE" = "#097cef", "FALSE" = "white"),
                                                                          score_group= c(high = "black", low = "red")),
                                               
                                               
                                               show_legend = c(FALSE, FALSE, FALSE, FALSE), annotation_name_side = "top")


row_ha_two = ComplexHeatmap::HeatmapAnnotation( your_gene = b$gene_of_interested,
                                                which = "row", col = list( 
                                                  
                                                  your_gene = c(gene_of_interest = "red", not_gene_of_interest = "white")
                                                  
                                                ), show_legend = c(FALSE))



p_RT_rate_expression <- ComplexHeatmap::Heatmap(RT_rate_across_samples,  cluster_rows =hc_row, cluster_columns = hc_col, top_annotation = column_ha,
                                                col = cols,left_annotation = row_ha_one, right_annotation = row_ha_two, row_split = FIG5_K_GENES, column_split = 10, show_row_names = FALSE,
                                                show_column_names = FALSE,  width = 10, height = 20,  heatmap_legend_param = list(
                                                  legend_direction = "horizontal", title = "", at = c(1,2,10),
                                                  labels = c("Exp-SCR-", "Exp-SCR+", "Exp+SCR+")))

ComplexHeatmap::draw(p_RT_rate_expression,heatmap_legend_side="right", annotation_legend_side = "top")




######here i will do color based on SCR rate
#white  =  not expressed
#light_blue =  expressed but now scr



RT_rate_matrix <- acast(final_data_for_heatmap, cds_id ~ Custom.file.name, function(x) {sort(as.character(x))[1]},
           value.var = 'RT_rate', fill = 'none')

class(RT_rate_matrix) <- "numeric"

RT_rate_matrix = RT_rate_matrix[rownames(c), ]

# c: 1 = not expressed, 2 = expressed non-SCR, 10 = SCR detected
# RT_rate_matrix: 0-1 values

heat_mat <- c

# Replace SCR-positive cells by RT rate
heat_mat[c == 10] <- RT_rate_matrix[c == 10]

# Keep not expressed / expressed non-SCR as special values
# use negative values to avoid overlap with RT_rate 0-1
heat_mat[c == 1] <- -2
heat_mat[c == 2] <- -1





col_fun <- colorRamp2(
  c(-2, -1, 0.001, 0.1, 0.25, 0.5, 1),
  c(
    "white",      # not expressed
    "#D6EAF8",   # expressed, no SCR

    # "#081d58",    # almost zero SCR
    # "#253494",

    "#FFD700",
    "#FFB700",
    "#FF4500",
    "#EB1515",# orange-red
    "#7A0019"# strongest SCR
  )
)




row_ha_one = ComplexHeatmap::HeatmapAnnotation(conserved = b$conserved ,
                                               TGA = b$stop_codon  == "TGA",
                                               TAA = b$stop_codon  == "TAA",
                                               TAG = b$stop_codon  == "TAG",
                                               
                                               which = "row", col = list( conserved= c(conservation_SCR = "darkgreen", non_SCR = "white") ,
                                                                          TGA= c("TRUE" = "black", "FALSE" = "white"),
                                                                          TAA =  c("TRUE" = "grey90", "FALSE" = "white"),
                                                                          TAG =  c("TRUE" = "grey30", "FALSE" = "white")
                                                                          
                                                                          
                                               ), show_legend = c(FALSE, FALSE, FALSE, FALSE), annotation_name_side = "top")


Sample_category = c(
  "ovaries" = "#B455A0",
  "oocyte" = "#F0A6CA",
  "early_embryo" = "#FFF3B0",
  "mid_embryo" = "#E09F3E",
  "late_embryo" = "#90A955",
  "heads" = "#2D6A4F",
  "larvae" = "#3A86FF",
  "pupae" = "#90DBF4",
  "bodies" = "#A98467",
  "S2_cells" = "#8C8C8C"
)
nuclease = c(
  "MNase" = "#EDEDED",
  "T1" = "#9E9E9E",
  "RNAseI" = "#000000"
)

column_ha = ComplexHeatmap::HeatmapAnnotation(Sample_category = my_sample_col$Sample_category,
                                              nuclease = my_sample_col$nuclease,
                                              col =  list(Sample_category = c("bodies" = "#A98467", "early_embryo" = "#FFF3B0", "heads" = "#2D6A4F", "larvae" = "#3A86FF", "late_embryo" = "#90A955",  "mid_embryo" = "#E09F3E", "oocyte" = "#F0A6CA", "ovaries" = "#B455A0",  "pupae" = "#90DBF4", "S2_cells" = "#8C8C8C"),
                                                          nuclease = c("MNase" = "#EDEDED", "RNAseI" = "#000000", "T1" ="#9E9E9E")),  
                                              annotation_legend_param = list(Sample_category =  list( heatmap_legend_side="top", direction = "horizontal", nrow=1 ),
                                                                             nuclease =  list( heatmap_legend_side="top", direction = "horizontal", nrow=1 )), show_annotation_name = c(Sample_category = FALSE))



p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  heat_mat,
  cluster_rows = hc_row,
  cluster_columns = hc_col,
  top_annotation = column_ha,
  col = col_fun,
  left_annotation = row_ha_one,
  row_split = FIG5_K_GENES,
  column_split = FIG5_K_SAMPLES,
  show_row_names = FALSE,
  show_column_names = FALSE,
  width = 10,
  height = 20,
  heatmap_legend_param = list(
    legend_direction = "horizontal",
    title = "SCR rate",
    at = c(-1, -0.5, 0, 0.25, 0.5, 1),
    labels = c(
      "Not expressed",
      "Expressed, no SCR",
      "SCR: very low",
      "SCR: 0.25",
      "SCR: 0.5",
      "SCR: 1"
    )
  )
)
ComplexHeatmap::draw(p_RT_rate_expression,heatmap_legend_side="bottom", annotation_legend_side = "top")


pdf(GetoptLong::qq("heatmap_SCR_rate.pdf"), width = 5, height = 10)


p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  heat_mat,
  cluster_rows = hc_row,
  cluster_columns = hc_col,
  top_annotation = column_ha,
  col = col_fun,
    row_gap = unit(2, "mm"),  
column_gap = unit(2, "mm"), 
  left_annotation = row_ha_one,
  row_split = FIG5_K_GENES,
  column_split = FIG5_K_SAMPLES,
 column_title = NULL,            # << REMOVE COLUMN SPLIT NUMBERS
  column_title_gp = gpar(fontsize = 0),  # << ENSURE NO LABELS
  show_row_names = FALSE,
  show_column_names = FALSE,
  # width = 10,
  # height = 20,
  heatmap_legend_param = list(
    legend_direction = "horizontal",
    title = "SCR rate",
    at = c(-1, -0.5, 0, 0.25, 0.5, 1),
    labels = c(
      "Not expressed",
      "Expressed, no SCR",
      "SCR: very low",
      "SCR: 0.25",
      "SCR: 0.5",
      "SCR: 1"
    )
  )
)
ComplexHeatmap::draw(p_RT_rate_expression,heatmap_legend_side="bottom", annotation_legend_side = "top")




dev.off()


########################33plot to measure SCR rate


cuttree_vector <- c(FIG5_K_GENES)

for (var1 in cuttree_vector){
  
  all_clusters_table<-dendextend::cutree(hc_row, k=var1,  order_clusters_as_data = FALSE)
  all_clusters_table<-as.data.frame(all_clusters_table)
  all_clusters_table$cds_id <- rownames(all_clusters_table)
  
  all_clusters_table$transcript_id = gsub("_second_orf", "", all_clusters_table$cds_id)
  all_clusters_table <- merge( all_clusters_table,non_counts_info[!duplicated(non_counts_info$transcript_id),c("transcript_id", "gene_ID")], "transcript_id")
  
  
  all_clusters_table$gene_name <-  mapIds(org.Dm.eg.db,
                                          keys=as.character( all_clusters_table$gene_ID),
                                          column="GENENAME",
                                          keytype = 'FLYBASE',
                                          multiVals="first")
  
  
  all_clusters_table$symbol <- mapIds(org.Dm.eg.db,
                                      keys=as.character( all_clusters_table$gene_ID),
                                      column="SYMBOL",
                                      keytype = 'FLYBASE',
                                      multiVals="first") }

# row clusters already created:
gene_clusters <- all_clusters_table %>%
  dplyr::rename(gene_cluster = all_clusters_table) %>%
  dplyr::select(cds_id, gene_cluster)

# column/sample clusters from heatmap dendrogram
sample_clusters <- dendextend::cutree(
  hc_col,
  k = FIG5_K_SAMPLES,
  order_clusters_as_data = FALSE
)

sample_clusters <- data.frame(
  Custom.file.name = names(sample_clusters),
  sample_cluster = as.integer(sample_clusters)
)


scr_detected_long <- reshape2::melt(
  c,
  varnames = c("cds_id", "Custom.file.name"),
  value.name = "SCR_status"
) %>%
  filter(SCR_status == 10) %>%
  left_join(
    reshape2::melt(
      RT_rate_matrix,
      varnames = c("cds_id", "Custom.file.name"),
      value.name = "RT_rate"
    ),
    by = c("cds_id", "Custom.file.name")
  ) %>%
  mutate(RT_rate = as.numeric(RT_rate)) %>%
  filter(!is.na(RT_rate))



sample_metadata <- data.frame(
  Custom.file.name = rownames(my_sample_col),
  my_sample_col,
  row.names = NULL
)

RATE_CL <- if (nzchar(Sys.getenv("FIG5_RATE_CLUSTERS"))) as.integer(strsplit(Sys.getenv("FIG5_RATE_CLUSTERS"), ",")[[1]]) else
  if (FIG5_K_GENES == 8) c(1, 2, 6, 7, 8) else seq_len(FIG5_K_GENES)
rt_long <- scr_detected_long %>%
  left_join(gene_clusters, by = "cds_id") %>%
  left_join(sample_clusters, by = "Custom.file.name") %>%
  left_join(sample_metadata, by = "Custom.file.name") %>%
  filter(
    # SCR-rate plot: published clusters 1,2,6,7,8 (k = 8); another k: all clusters unless FIG5_RATE_CLUSTERS is set
    gene_cluster %in% RATE_CL,
    sample_cluster %in% seq_len(FIG5_K_SAMPLES)
  )


rt_cluster <- rt_long %>%
  group_by(
    cds_id,
    gene_cluster,
    sample_cluster
  ) %>%
  summarise(
    mean_RT_rate = mean(log2(RT_rate + 0.000001), na.rm = TRUE),
    mean_RT_rate_back = 2^mean_RT_rate  - 0.000001 ,
    n_samples = n(),
    .groups = "drop"
  )


rt_long_no_outliers <- rt_cluster %>%
  group_by(gene_cluster, sample_cluster) %>%
  filter(
    between(
      mean_RT_rate_back ,
      quantile(mean_RT_rate_back , 0.05, na.rm = TRUE),
      quantile(mean_RT_rate_back , 0.95, na.rm = TRUE)
    )
  ) %>%
  ungroup()

plot <- ggplot(
  rt_cluster,
  aes(
    x = factor(sample_cluster),
    y = mean_RT_rate_back ,
    # fill = nuclease,
    # color = nuclease,
    # group = interaction(sample_cluster, nuclease)
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.4,
      width = 0.8, 
    linewidth = 0.5,# increase
  scale = "width",
    position = position_dodge(width = 1)
  ) +
  geom_boxplot(
    width = 0.25, 
    outlier.shape = NA,
    fill = NA,
    color = "black",
    linewidth = 0.3,
    position = position_dodge(width = 1)
  ) +
  geom_point(
    color = "black",
    alpha = 0.4,
    size = 0.75,
    stroke = 0,
    position = position_jitterdodge(
      jitter.width = 0.25,
      dodge.width = 1
    )
  ) +
  facet_wrap(~ gene_cluster, ncol = 1) +
# scale_y_continuous(
#   breaks = log2(c(
#     0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 1,2
#   ) + 1e-6),
#   labels = c(
#     "0.001", "0.01", "0.05", "0.1", "0.25", "0.5", "1","2"
#   )
# ) +

  scale_fill_manual(values = c(
    "MNase" = "grey60",
    "RNAseI" = "black",
    "T1" = "#cab2d6"
  )) +
  scale_color_manual(values = c(
    "MNase" = "grey60",
    "RNAseI" = "black",
    "T1" = "#cab2d6"
  )) +
  labs(
    x = "Sample cluster",
    y = "SCR rate",
    fill = "Nuclease",
    color = "Nuclease"
  ) +
  geom_hline(
  yintercept = 0.25,
  linetype = "dashed",
  color = "darkred",
  linewidth = 0.5
) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(face = "bold")
  ) + coord_cartesian(ylim = c(0, 1))

ggsave("SCR_rate.pdf", plot, width =6, height = 11)
cuttree_vector <- c(FIG5_K_GENES)

for (var1 in cuttree_vector){
  
  all_clusters_table<-dendextend::cutree(hc_row, k=var1,  order_clusters_as_data = FALSE)
  all_clusters_table<-as.data.frame(all_clusters_table)
  all_clusters_table$cds_id <- rownames(all_clusters_table)
  
  all_clusters_table$transcript_id = gsub("_second_orf", "", all_clusters_table$cds_id)
  all_clusters_table <- merge( all_clusters_table,non_counts_info[!duplicated(non_counts_info$transcript_id),c("transcript_id", "gene_ID")], "transcript_id")
  
  
  all_clusters_table$gene_name <-  mapIds(org.Dm.eg.db,
                                          keys=as.character( all_clusters_table$gene_ID),
                                          column="GENENAME",
                                          keytype = 'FLYBASE',
                                          multiVals="first")
  
  
  all_clusters_table$symbol <- mapIds(org.Dm.eg.db,
                                      keys=as.character( all_clusters_table$gene_ID),
                                      column="SYMBOL",
                                      keytype = 'FLYBASE',
                                      multiVals="first")
  
  # change 5 (cont.): GO background as defined in final_paper_figures.Rmd line 6285 (assumption: same table state; Likely)
  universe <- as.character(unique(unique(FPKM_not_log_ribo$gene_ID)))
  GO_table <- data.frame()
  for (var2 in c(1:var1)){
    gene_list <- na.omit(all_clusters_table[all_clusters_table$all_clusters_table == var2,]$gene_ID )
    
    
    
    go_enrich <- enrichGO(gene = gene_list,
                          universe = universe,
                          OrgDb = org.Dm.eg.db, 
                          keyType="ENSEMBL",
                          readable = T,
                          ont = "BP",
                          pvalueCutoff = 0.05, 
                          qvalueCutoff = 0.05)
    
    
    #go_enrich_simple <- simplify(go_enrich, cutoff=0.8, by="p.adjust", select_fun=min)
    
    cluster_summary <- data.frame(go_enrich)
    
    if (nrow(cluster_summary) == 0){
      GO_table <- GO_table
    }else{
      cluster_summary$cluster <- as.numeric(var2)
      GO_table <- rbind(GO_table,cluster_summary)
    }
  } 
}  

write.table(all_clusters_table, "cluster_table_new_version.csv", sep = "\t", quote = FALSE, row.names = FALSE)
#for each cluster from GO_table  choose 3 best term based on q value
#terms_for_heatmap = GO_table [!duplicated(GO_table$geneID), ]%>% group_by(cluster) %>% top_n(4, -qvalue) #here make sure that there are only 3 rows

terms_for_heatmap <- GO_table %>%
  distinct(geneID, .keep_all = TRUE) %>%
  group_by(cluster) %>%
  slice_head(n = 6)

write.csv(
  terms_for_heatmap,
  "terms_for_heatmap.csv",
  row.names = FALSE
)
#create a list for all 9 clusters and if cluster was annotated put terms_for_heatmap in the list
text_for_heatmap <- list()

vector_of_annotated_clusters = c()

for (var2 in seq_len(var1)) {
  if (var2 %in% terms_for_heatmap$cluster) {

    descs <- terms_for_heatmap$Description[terms_for_heatmap$cluster == var2]
    # One string per cluster (with embedded newlines)
    text_for_heatmap[[var2]] <- paste(descs, collapse = "\n")

    vector_of_annotated_clusters <- c(vector_of_annotated_clusters, var2)
  } else {
    text_for_heatmap[[var2]] <- NA
  }
}





split = all_clusters_table$all_clusters_table

names(split) <- NULL

names(text_for_heatmap) <- c(1:var1)




align_to = split(seq_along(split), split)


#skip this
pdf(GetoptLong::qq("heatmap_0_1_go_version2.pdf"), width = 9, height = 8)


p_RT_rate_expression <- ComplexHeatmap::Heatmap(RT_rate_across_samples,  cluster_rows =hc_row, cluster_columns = hc_col, top_annotation = column_ha,
                                                col = cols,left_annotation = row_ha_one,  row_split = FIG5_K_GENES, column_split = 10, show_row_names = FALSE,
                                                right_annotation = ComplexHeatmap::rowAnnotation(textbox = ComplexHeatmap::anno_textbox(align_to[vector_of_annotated_clusters], 
                                                                                                                                        text_for_heatmap[vector_of_annotated_clusters], 
                                                                                                                                        background_gp = gpar(fill = "white", col = "#AAAAAA"), gp = gpar(col = "black"))),
                                                show_column_names = FALSE,  width = 10, height = 20,  heatmap_legend_param = list(
                                                  legend_direction = "horizontal", title = ""))

ComplexHeatmap::draw(p_RT_rate_expression,heatmap_legend_side="bottom", annotation_legend_side = "top")


dev.off()




###new annotation of the cluster


# b<- as.data.frame(a[, c("annotated", "stop_codon" , "final_score",  "Conservation.main", "seq_identity_nt.second", "seq_identity_prot.second", "length_second_orf", "gene_ID")])

b<- as.data.frame(a[, c("annotated", "stop_codon" , "final_score",  "stop_codon_identity_nt.main", "seq_identity_nt.second", "seq_identity_prot.second", "length_second_orf", "gene_ID")])

rownames(b) <- rownames(a)

colnames(b)[1] <- "conserved"


b = merge(b, all_clusters_table[, c("gene_ID", "all_clusters_table")], "gene_ID", sort = FALSE)



cluster_summary <- b %>%
  group_by(all_clusters_table) %>%
  summarise(mean_score = mean(final_score, na.rm = TRUE),
            median_score = median(final_score, na.rm = TRUE),
            mean_sc_conesrvation = mean(stop_codon_identity_nt.main, na.rm = TRUE),
            median_sc_conesrvation = median(stop_codon_identity_nt.main, na.rm = TRUE),
            mean_nt = mean(seq_identity_nt.second, na.rm = TRUE),
            median_nt = median(seq_identity_nt.second, na.rm = TRUE),
            mean_prot = mean(seq_identity_prot.second, na.rm = TRUE),
            median_prot = median(seq_identity_prot.second, na.rm = TRUE),
            mean_len = mean( length_second_orf, na.rm = TRUE),
            median_len = median( length_second_orf, na.rm = TRUE)
           )

library(circlize)

col_score <- colorRamp2(
  c(min(cluster_summary$mean_score), median(cluster_summary$mean_score), max(cluster_summary$mean_score)),
  c("grey90", "grey40", "black")
)

col_conserv <- colorRamp2(
  c(min(cluster_summary$mean_sc_conesrvation), median(cluster_summary$mean_sc_conesrvation), max(cluster_summary$mean_sc_conesrvation)),
  c("grey90", "grey40", "black")
)

col_nt <- colorRamp2(
  c(min(cluster_summary$mean_nt), median(cluster_summary$mean_nt), max(cluster_summary$mean_nt)),
   c("grey90", "grey40", "black")
)

col_prot <- colorRamp2(
  c(min(cluster_summary$mean_prot), median(cluster_summary$mean_prot), max(cluster_summary$mean_prot)),
   c("grey90", "grey40", "black")
)

col_len <- colorRamp2(
  c(min(cluster_summary$mean_len), median(cluster_summary$mean_len), max(cluster_summary$mean_len)),
  c("grey90", "grey40", "black")
)


row_clusters <- as.numeric(b$all_clusters_table)
row_ha_scores <- rowAnnotation(
  "Mean Score" = anno_simple(
    cluster_summary$mean_score[row_clusters], col = col_score, width = unit(3, "mm")),
  "Conservation" = anno_simple(
    cluster_summary$mean_sc_conesrvation[row_clusters], col = col_conserv, width = unit(3, "mm")),
  "NT identity" = anno_simple(
    cluster_summary$mean_nt[row_clusters], col = col_nt, width = unit(3, "mm")),
  "PROT identity" = anno_simple(
    cluster_summary$mean_prot[row_clusters], col = col_prot, width = unit(3, "mm")),
  "Length" = anno_simple(
    cluster_summary$mean_len[row_clusters], col = col_len, width = unit(3, "mm"))
)


#skip this
pdf(GetoptLong::qq("heatmap_0_1_features.pdf"), width = 9, height = 8)


p_RT_rate_expression <- ComplexHeatmap::Heatmap(c,  cluster_rows =hc_row, cluster_columns = hc_col, top_annotation = column_ha,
                                                col = cols,left_annotation = row_ha_one,  row_split = FIG5_K_GENES, column_split = 10, show_row_names = FALSE,
                                                right_annotation = row_ha_scores,
                                                show_column_names = FALSE,  width = 10, height = 20,  heatmap_legend_param = list(
                                                  legend_direction = "horizontal", title = ""))

ComplexHeatmap::draw(p_RT_rate_expression,heatmap_legend_side="bottom", annotation_legend_side = "top")


dev.off()






right_ann_combined <- ComplexHeatmap::rowAnnotation(
  "Mean Score" = anno_simple(
    cluster_summary$mean_score[row_clusters],
    col = col_score,
    width = unit(3, "mm")
  ),
  "Conservation" = anno_simple(
    cluster_summary$mean_sc_conesrvation[row_clusters],
    col = col_conserv,
    width = unit(3, "mm")
  ),
  "NT identity" = anno_simple(
    cluster_summary$mean_nt[row_clusters],
    col = col_nt,
    width = unit(3, "mm")
  ),
  "PROT identity" = anno_simple(
    cluster_summary$mean_prot[row_clusters],
    col = col_prot,
    width = unit(3, "mm")
  ),
  "Length" = anno_simple(
    cluster_summary$mean_len[row_clusters],
    col = col_len,
    width = unit(3, "mm")
  ),
  textbox = ComplexHeatmap::anno_textbox(
    align_to[vector_of_annotated_clusters],
    text_for_heatmap[vector_of_annotated_clusters],
    background_gp = gpar(fill = "white", col = "#AAAAAA"),
    gp = gpar(col = "black")
  )
)

#skip this
pdf(GetoptLong::qq("heatmap_0_1_features_and_go_8.pdf"), width = 9, height = 8)
p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  RT_rate_across_samples,
  cluster_rows = hc_row, cluster_columns = hc_col,
  top_annotation = column_ha,
  col = cols,
  left_annotation = row_ha_one,
  row_split = 7, column_split = 10,
  show_row_names = FALSE,
  show_column_names = FALSE,
  right_annotation = right_ann_combined,
  heatmap_legend_param = list(
    legend_direction = "horizontal", title = ""
  )
)

ComplexHeatmap::draw(p_RT_rate_expression,
                     heatmap_legend_side = "bottom",
                     annotation_legend_side = "top")

dev.off()





cluster_verified_genes <-all_clusters_table %>%
  filter(tolower(symbol) %in% c("kel","heca","tj","vvl","syn","sps2","bthd", "dark", "mif3", "yem", "bi", "tadr", "hk", "cg6282","adgf-a")) %>%   # keep only verified genes
  group_by(all_clusters_table) %>%
  summarise(verified_names = paste(symbol, collapse = ", ")) %>%
  as.data.frame()


#create a list for all 9 clusters and if cluster was annotated put terms_for_heatmap in the list
text_for_heatmap_symbols <- list()

vector_of_annotated_clusters_symbols = c()

for (var2 in c(1:var1)){
  if (var2 %in% cluster_verified_genes$all_clusters_table){
    text_for_heatmap_symbols[[var2]] <- cluster_verified_genes [cluster_verified_genes$all_clusters_table == var2,]$verified_names
    vector_of_annotated_clusters_symbols  <- c(vector_of_annotated_clusters_symbols , var2)
  }else{
    text_for_heatmap_symbols[[var2]] <- NA
  }
}
names(text_for_heatmap_symbols) <- c(1:var1)


b = merge(b, all_clusters_table[, c("gene_ID", "symbol")],"gene_ID",  sort = FALSE)

b= b %>% mutate(verified_genes = case_when(tolower(symbol) %in% c("kel","heca","tj","vvl","syn","sps2","bthd", "dark", "mif3", "yem", "bi", "tadr", "hk", "cg6282", "adgf-a") ~ symbol,
                                           TRUE ~ NA))


#skip this

pdf(GetoptLong::qq("heatmap_0_1_features_and_go.pdf"), width = 12, height = 10)
p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  RT_rate_across_samples,
  cluster_rows = hc_row, cluster_columns = hc_col,
  top_annotation = column_ha,
  col = cols,
  left_annotation = row_ha_one,
  row_split = FIG5_K_GENES, column_split = 10,
  show_row_names = FALSE,
  show_column_names = FALSE,
  right_annotation = right_ann_combined,
  heatmap_legend_param = list(
    legend_direction = "horizontal", title = ""
  )
)

ComplexHeatmap::draw(p_RT_rate_expression,
                     heatmap_legend_side = "bottom",
                     annotation_legend_side = "top")

dev.off()


#use this

right_ann_combined <- ComplexHeatmap::rowAnnotation(
"Verified SCR genes" = ComplexHeatmap::anno_mark(
    at = which(!is.na(b$verified_genes)),                     # numeric row indices
    labels = b$verified_genes[ which(!is.na(b$verified_genes))],               # gene symbols
    labels_gp = gpar(fontsize = 12)
), 
  
  textbox = ComplexHeatmap::anno_textbox(
    align_to[vector_of_annotated_clusters],
    text_for_heatmap[vector_of_annotated_clusters],
    background_gp = gpar(fill = "white", col = "#AAAAAA"),
    gp = gpar(col = "black"),
    max_width = unit(5, "mm")   # <<< ADJUST THIS
  ),
  width = NULL
    
)

#this is the right one
pdf(GetoptLong::qq("heatmap_0_1_only_symbols_and_go_test_version4_lessterms.pdf"), width = 8, height = 10)
p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  RT_rate_across_samples,
  cluster_rows = hc_row, cluster_columns = hc_col,
  top_annotation = column_ha,
  col = cols,
  row_gap = unit(2, "mm"),  
column_gap = unit(2, "mm"),  
  row_split = FIG5_K_GENES, column_split = FIG5_K_SAMPLES,
    column_title = NULL,            # << REMOVE COLUMN SPLIT NUMBERS
  column_title_gp = gpar(fontsize = 0),  # << ENSURE NO LABELS
  show_row_names = FALSE,
  show_column_names = FALSE,
  right_annotation = right_ann_combined,
heatmap_legend_param = list(
                                                  legend_direction = "horizontal", title = "", at = c(1,2,10),nrow = 1,
                                                  labels = c("Exp-SCR-", "Exp+SCR-", "Exp+SCR+"))
)

ComplexHeatmap::draw(p_RT_rate_expression,
                     heatmap_legend_side = "bottom",
                     annotation_legend_side = "top")

dev.off()

c = b

common_theme <- theme_classic(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 12, lineheight = 0.9),
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5),
    panel.spacing = unit(0.5, "lines")
  )


# change 6: clusters_rev (plot ordering only) came from the session; defined as in the Fig. 5 plotting script
clusters_rev <- rev(sort(unique(c$all_clusters_table)))
p_conserved <- c %>%
  group_by(all_clusters_table, conserved) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(all_clusters_table) %>%
  mutate(perc = 100 * n / sum(n)) %>%
  ungroup() %>%
  mutate(
    metric = "SCR Prediction\n",
    conserved = factor(conserved, levels = c("non_SCR", "conservation_SCR"))
  ) %>%
  ggplot(aes(x = perc, y = factor(all_clusters_table, levels = clusters_rev), fill = conserved)) +
  geom_col(width = 0.6) +
  facet_wrap(~metric) +
  scale_fill_manual(
    values = c("conservation_SCR" = "darkgreen", "non_SCR" = "grey60")
  ) +
scale_y_discrete(limits = clusters_rev, expand = expansion(mult = c(0, 0))) +
  common_theme +
  theme(
    axis.text.y = element_blank()
  )

print(p_conserved)


p_stop <-c %>%
  group_by(all_clusters_table, stop_codon) %>%
  summarise(n = n(), .groups="drop") %>%
  group_by(all_clusters_table) %>%
  mutate(perc = 100 * n / sum(n)) %>%
  mutate(metric = "Stop codon\n") %>%
  ggplot(aes(x = perc, y = factor(all_clusters_table, levels = clusters_rev), fill = stop_codon)) +
  geom_col(color = "black", width= 0.6) +
  facet_wrap(~metric)+
  scale_fill_manual(values = c("TAA" = "white", "TAG" = "grey", "TGA" = "black")) + 
    scale_y_discrete(limits = clusters_rev, expand = expansion(mult = c(0, 0))) +
  common_theme +
  theme(
    axis.text.y = element_blank()
  )

print(p_stop)

# c$Conservation.main = b$Conservation.main / 100
# c$length_second_orf = log10(b$length_second_orf + 0.01)


#c$stop_codon_identity_nt.main = b$stop_codon_identity_nt.main / 100
c$ length_second_orf_log10 = log10(b$length_second_orf + 0.01)


metrics_long <- c %>%
  dplyr::select(
    all_clusters_table,
    stop_codon_identity_nt.main,
    #seq_identity_nt.second,
    seq_identity_prot.second,
    length_second_orf_log10
  ) %>%
  pivot_longer(
    cols = -all_clusters_table,
    names_to = "metric",
    values_to = "value"
  )

metrics_long <- metrics_long %>%
  mutate(metric = recode(metric,
    "stop_codon_identity_nt.main"        = "SC conservation",
    #"seq_identity_nt.second"   = "NT identity",
    "seq_identity_prot.second" = "Prot identity",
    "length_second_orf_log10"        = "SCR extension len\n(log10)"
  ))

medians_df <- metrics_long %>%
  group_by(all_clusters_table, metric) %>%
  summarise(median_value = median(value, na.rm = TRUE), .groups = "drop")


medians_df$y_pos <- as.numeric(factor(medians_df$all_clusters_table))
clusters_rev <- rev(sort(unique(metrics_long$all_clusters_table)))
medians_df$y_pos <- match(medians_df$all_clusters_table, clusters_rev)
ridge_half_height <- 1   # adjust if ridges overlap


library(ggridges)
p_ridges <- metrics_long %>%
  ggplot(aes(
    x = value,
    y = factor(all_clusters_table, levels = clusters_rev)
  )) +
  geom_density_ridges(
    scale = 1.2,
    alpha = 0.7,
    size = 0.3,
    color = "black"
  ) +
  geom_segment(
    data = medians_df,
    aes(
      x = median_value,
      xend = median_value,
      y = y_pos,
      yend = y_pos + ridge_half_height
    ),
    color = "darkred",
    linewidth = 0.5,
    linetype = "dashed"
  ) +
  facet_wrap2(~ metric, ncol = 4, scales = "free_x") +
  facetted_pos_scales(
    x = list(
      metric == "Prot identity" ~ scale_x_continuous(breaks = c(0, 1)),
      metric == "SC conservation" ~ scale_x_continuous(
        limits = c(0.5, 1),
        breaks = c(0.5, 1),
        oob = scales::oob_keep
      ),
      metric == "SCR extension\n(log10)" ~ scale_x_continuous(breaks = c(1, 2, 3))
    )
  ) +
    scale_y_discrete(limits = clusters_rev, expand = expansion(mult = c(0, 0))) +
  common_theme +
  theme(
    legend.position = "none"
  )
print(p_ridges)

final_figure = cowplot::plot_grid(p_ridges, 
                                  p_stop + theme(legend.position = "none"), 
                                  p_conserved + theme(legend.position = "none"), rel_widths = c(1,0.4,0.4), ncol = 3)
 final_figure 
 
 ggsave("cluster_annotation_new_heatmap.jpeg", final_figure, width = 7,height = 12)
  ggsave("cluster_annotation_new_heatmap_version_2.pdf", final_figure, width = 7,height = 12)
  
  
  
  
  
  
####saving _for atlas new version

#coloring
write.table(RT_rate_across_samples, file="matirx_for_heatmap_8_and_more_version2.tsv")
#clustering of rows no need
#write.table(d , "matrix_for_rows_8_and_more_version2.tsv")
#clustering of colums no need
#write.table(second_orf_FPKM_heatmap, "matrix_for_columns_8_and_more_version2.tsv")
#annotation of rows
write.table(b, "row_annotation_8_and_more_version2.tsv")
#annotation of colums
write.table(my_sample_col, "col_annotation_8_and_more_version2.tsv")


# dd_row <- dist(c, method = "euclidean")
# hc_row <- hclust(dd_row, method = cluster_method_var)
# 
# 
# dd_col <- dist(t(c), method = "euclidean")
# hc_col <- hclust(dd_col, method = cluster_method_var)
