# bioRxiv v1 Figure 5 (revision Fig. 4): heatmap layer (published sample palette)
# FAITHFUL COPY of M. Mariotti's code/fig4.optionB_greys_heatmap.R (archive scr-fig4.tar.gz, md5 75bce444214cf65d53597d7fb4218409).
# Only change: removed library(NGLVieweR) (Shiny viewer, unused, not installed).
# Reads input/*, writes output/* relative to the working directory: run via workflow/figures/run_fig5_v1.sh.
# Published panel = this output + manual edits during figure assembly (headers, legends, colours; see docs/OPEN_QUESTIONS.md OQ60).
# global.R

# Load necessary libraries
library(shiny)
library(bslib)
library(dplyr)
FIG5_TB <- as.numeric(strsplit(Sys.getenv("FIG5_TIER_BOUNDARIES", "12,8,4"), ",")[[1]]); stopifnot(length(FIG5_TB) == 3)   # tier boundaries (default = published 12/8/4; V05: 12,9,6)
# number of gene clusters (heatmap rows) and sample groups (columns); defaults = published 8 and 5 (user 2026-12-04: option 7 / 4)
FIG5_K_GENES <- as.integer(Sys.getenv("FIG5_K_GENES", "8")); FIG5_K_SAMPLES <- as.integer(Sys.getenv("FIG5_K_SAMPLES", "5"))
library(ggplot2)
library(stringr)
library(plotly)
library(ComplexHeatmap)
if (requireNamespace("InteractiveComplexHeatmap", quietly = TRUE)) library(InteractiveComplexHeatmap)
library(DT)
library(reshape2)
library(shinydashboard)
library(RColorBrewer)
library(shinycssloaders)
library(shinyjs)
library(shinythemes)
library(grid)
library(circlize)
library(Biostrings)
library(catmaply)
library(org.Dm.eg.db)

# Local reproduction helpers
library(tidyr)
library(ggridges)
library(ggh4x)
library(cowplot)
library(AnnotationDbi)

# Define global helper function for data loading and processing
load_and_process_data <- function(file_path) {
  data <- read.delim(file_path, stringsAsFactors = FALSE)
  data <- data %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
  return(data)
}




#####creat table with information about genes:

###ML table with a lot of metrics up to Final score (1-15)
ML_data <- load_and_process_data("input/three_models_joint_Jungreis_with_col_names_version6_with_reb.tsv")

#RNA and protein sequences for Canonical cds = main_orf and SCR extension = second_orf
table_for_r_with_all_sequences_with_more_info <- read.delim("input/table_for_r_with_all_sequences_with_more_info.tsv")
table_for_r_with_all_sequences_with_more_info <- table_for_r_with_all_sequences_with_more_info %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))

#create stop codon column
stop_tbl <- table_for_r_with_all_sequences_with_more_info %>%
  dplyr::select(gene_ID, transcript_id, region, rna_seq) %>%
  mutate(
    stop_codon = str_sub(rna_seq, -3, -1)  # last 3 nt
  ) %>%
  dplyr::select(-rna_seq) %>%
  tidyr::pivot_wider(
    names_from  = region,
    values_from = stop_codon,
    names_prefix = "stop_"
  ) %>%
  dplyr::rename(
    stop_codon_main   = stop_main_orf,
    stop_codon_second = stop_second_orf
  ) %>%
  dplyr::select(gene_ID, transcript_id, stop_codon_main, stop_codon_second)

stop_tbl


ML_data <- merge(ML_data, stop_tbl, by = c("gene_ID","transcript_id"), all.x = TRUE)



#tier group
ML_data = ML_data %>% mutate(
  tier_group = case_when(
    #Jungreis_predicted == "TRUE" ~ "conserved",
    final_score >= FIG5_TB[1] ~ "Tier 1",
    final_score >= FIG5_TB[2]  ~ "Tier 2",
    final_score >= FIG5_TB[3]  ~ "Tier 3",
    TRUE              ~ "Tier 4"
  )
)


### annotation of genes base don cluster on heatmap
cluster_table_new_version <- read.delim("input/cluster_table_new_version.csv")
colnames(cluster_table_new_version)[2] = "heatmap_cluster_rows"
cluster_desc <- c(
  "1" = "Neuron-specific SCR",
  "2" = "Neuron-specific expression + SCR",
  "3" = "No tissue specificity; stochastic SCR",
  "4" = "No tissue specificity; stochastic SCR",
  "5" = "No tissue specificity; stochastic SCR",
  "6" = "S2 cell-specific SCR",
  "7" = "SCR detected in majority of samples",
  "8" = "SCR in S2 cells, heads, bodies, late embryo"
)


cluster_table_new_version$cluster_description <- 
  cluster_desc[as.character(cluster_table_new_version$heatmap_cluster_rows)]

ML_data <- merge(ML_data, cluster_table_new_version[, c("gene_ID", "heatmap_cluster_rows", "cluster_description")], by = c("gene_ID"), all.x = TRUE)
ML_data <- ML_data [order(-ML_data$final_score), ]


#####################################################here the full replicate for figure 4. heatmp

###load matrix for heatmap construction
matirx_for_heatmap_8_and_more <- read.csv("input/matirx_for_heatmap_8_and_more_version2.tsv", sep="", stringsAsFactors=FALSE)
row_annotation_8_and_more <- read.csv("input/row_annotation_8_and_more_version2.tsv", sep="", stringsAsFactors=FALSE)
col_annotation_8_and_more <- read.csv("input/col_annotation_8_and_more_version2.tsv", sep="", stringsAsFactors=FALSE)



#create dendrogram base don matrix for row and colums
cluster_method_var = "ward.D2"
dd_row<- dist((matirx_for_heatmap_8_and_more), method = "euclidean")
hc_row <- hclust(dd_row, method = cluster_method_var)

dd_col <- dist(t(matirx_for_heatmap_8_and_more), method = "euclidean")
hc_col <- hclust(dd_col, method = cluster_method_var)




######create annotation of clysters based on GO terms ()i put 6 but I mannyally choose to put on the plot)

#create a list for all 8 clusters and if cluster was annotated put terms_for_heatmap in the list

terms_for_heatmap <- read.csv("input/terms_for_heatmap.csv")

text_for_heatmap <- list()
vector_of_annotated_clusters = c()
for (var2 in seq_len(8)) {
  if (var2 %in% terms_for_heatmap$cluster) {
    descs <- terms_for_heatmap$Description[terms_for_heatmap$cluster == var2]
    # One string per cluster (with embedded newlines)
    text_for_heatmap[[var2]] <- paste(descs, collapse = "\n")
    
    vector_of_annotated_clusters <- c(vector_of_annotated_clusters, var2)
  } else {
    text_for_heatmap[[var2]] <- NA
  }
}
split = cluster_table_new_version$heatmap_cluster_rows
names(split) <- NULL
names(text_for_heatmap) <- c(1:8)
align_to = split(seq_along(split), split)




#object to construct annotation for colums: sample type + nuclease type

my_sample_col <- col_annotation_8_and_more


# Option B sample palette, with larvae/pupae colors inverted.
# Nuclease palette: MNase very light grey, T1 grey, RNAseI black.
column_ha = ComplexHeatmap::HeatmapAnnotation(
  Sample_category = my_sample_col$Sample_category,
  nuclease = my_sample_col$nuclease,
  col = list(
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
    ),
    nuclease = c(
      "MNase" = "#EDEDED",
      "T1" = "#9E9E9E",
      "RNAseI" = "#000000"
    )
  ),
  annotation_legend_param = list(
    Sample_category = list(heatmap_legend_side = "top", direction = "horizontal", nrow = 1),
    nuclease = list(heatmap_legend_side = "top", direction = "horizontal", nrow = 1)
  ),
  show_annotation_name = c(Sample_category = FALSE)
)




# Change 2026-12-02 (behaviour-preserving for v1): the GO text boxes are added only when at least one cluster has terms
# (versions other than v1 run with an empty terms table, since the v1 terms describe the v1 clusters).
# Without the text boxes ComplexHeatmap stretches the matrix over the free page width, so the body width is fixed to the
# v1 body (275.5 pt incl. the column gaps; measured in the v1 PDF) and the sample columns keep the v1 proportions.
hm_body_width <- if (length(vector_of_annotated_clusters) == 0) unit(275.5, "pt") else NULL
if (length(vector_of_annotated_clusters) == 0) {
right_ann_combined <- ComplexHeatmap::rowAnnotation(
  "Verified SCR genes" = ComplexHeatmap::anno_mark(
    at = which(!is.na(row_annotation_8_and_more$verified_genes)),
    labels = row_annotation_8_and_more$verified_genes[ which(!is.na(row_annotation_8_and_more$verified_genes))],
    labels_gp = gpar(fontsize = 12)
  ),
  width = NULL
)
} else
right_ann_combined <- ComplexHeatmap::rowAnnotation(
  "Verified SCR genes" = ComplexHeatmap::anno_mark(
    at = which(!is.na(row_annotation_8_and_more$verified_genes)),                     # numeric row indices
    labels = row_annotation_8_and_more$verified_genes[ which(!is.na(row_annotation_8_and_more$verified_genes))],               # gene symbols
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

cols = c("white", "#85c0fa",  "black")

#this is the right one
pdf(GetoptLong::qq("output/fig4_heatmap_optionB_greys.pdf"), width = 13, height = 10)
p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  matirx_for_heatmap_8_and_more,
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
  width = hm_body_width,
  heatmap_legend_param = list(
    legend_direction = "horizontal", title = "", at = c(1,2,10),nrow = 1,
    labels = c("Exp-SCR-", "Exp+SCR-", "Exp+SCR+"))
)

ComplexHeatmap::draw(p_RT_rate_expression,
                     heatmap_legend_side = "bottom",
                     annotation_legend_side = "top")

dev.off()



#####################################################here the full replicate for figure 4. distribuitons




row_annotation_8_and_more$ length_second_orf_log10 = log10(row_annotation_8_and_more$length_second_orf + 0.01)
colnames(row_annotation_8_and_more)[9] = "cluster"

metrics_long <- row_annotation_8_and_more %>%
  dplyr::select(
    cluster,
    stop_codon_identity_nt.main,
    #seq_identity_nt.second,
    seq_identity_prot.second,
    length_second_orf_log10
  ) %>%
  pivot_longer(
    cols = -cluster,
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
  group_by(cluster, metric) %>%
  summarise(median_value = median(value, na.rm = TRUE), .groups = "drop")


medians_df$y_pos <- as.numeric(factor(medians_df$cluster))
clusters_rev <- rev(sort(unique(metrics_long$cluster)))
medians_df$y_pos <- match(medians_df$cluster, clusters_rev)
ridge_half_height <- 1   # adjust if ridges overlap





common_theme <- theme_classic(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 12, lineheight = 0.9),
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5),
    panel.spacing = unit(0.5, "lines")
  )


p_conserved <- row_annotation_8_and_more %>%
  group_by(cluster, conserved) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(cluster) %>%
  mutate(perc = 100 * n / sum(n)) %>%
  ungroup() %>%
  mutate(
    metric = "SCR Prediction\n",
    conserved = factor(conserved, levels = c("non_SCR", "conservation_SCR"))
  ) %>%
  ggplot(aes(x = perc, y = factor(cluster, levels = clusters_rev), fill = conserved)) +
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


p_stop <-row_annotation_8_and_more %>%
  group_by(cluster, stop_codon) %>%
  summarise(n = n(), .groups="drop") %>%
  group_by(cluster) %>%
  mutate(perc = 100 * n / sum(n)) %>%
  mutate(metric = "Stop codon\n") %>%
  ggplot(aes(x = perc, y = factor(cluster, levels = clusters_rev), fill = stop_codon)) +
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




library(ggridges)
p_ridges <- metrics_long %>%
  ggplot(aes(
    x = value,
    y = factor(cluster, levels = clusters_rev)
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


ggsave("cluster_annotation_new_heatmap_version_Marco.pdf", final_figure, width = 7,height = 12)





# I will nedd to update row annotation with colums

#1) list of genes identified by 3 methods (yes or no)

three_methods_genes <- read.csv("input/3_methods_genes.csv")

#2) screening results: at least 1 insert was significant for the gene in 1 rep only  (yes or no)

codon_rt_analysis_DGM <- read.delim("input/codon_rt_analysis_DGM.tsv")
all <- read.delim("input/info_about_library.tsv")

codon_rt_analysis_DGM <- merge(codon_rt_analysis_DGM, all[!duplicated(all$structure_id), c ("structure_id", "gene_ID", "location")], "structure_id", all.x = TRUE)

codon_rt_analysis_DGM$gene_name <-  mapIds(org.Dm.eg.db,
                                           keys=as.character(codon_rt_analysis_DGM$gene_ID),
                                           column="GENENAME",
                                           keytype = 'FLYBASE',
                                           multiVals="first")


codon_rt_analysis_DGM$symbol <- mapIds(org.Dm.eg.db,
                                       keys=as.character(codon_rt_analysis_DGM$gene_ID),
                                       column="SYMBOL",
                                       keytype = 'FLYBASE',
                                       multiVals="first")

###select_significant structures



medium_vs_low <- codon_rt_analysis_DGM[codon_rt_analysis_DGM$comp == "mediumVSlow2" & 
                                         codon_rt_analysis_DGM$center == "median"  ,]


medium_vs_low  <- medium_vs_low[rowSums(is.na(medium_vs_low )) != ncol(medium_vs_low ), ]

# Filter rep 1 and rep 2 into separate datasets
df_rep1 <-medium_vs_low %>% filter(rep == 1) %>% dplyr::select(structure_id, p, symbol, gene_ID, log2mfc, fdr)
df_rep2 <-medium_vs_low %>% filter(rep == 2) %>% dplyr::select(structure_id, p, symbol,gene_ID, log2mfc, fdr)

# Merge by `structure_id` to align replicates
df_merged <- inner_join(df_rep1, df_rep2,  by = c("structure_id", "symbol"), suffix = c("_rep1", "_rep2"))
df_merged_selected = df_merged[(df_merged$log2mfc_rep1 > 0 & df_merged$fdr_rep1 < 0.1 )&(
  df_merged$log2mfc_rep2 > 0& df_merged$fdr_rep2 < 0.1) , ]

df_best_per_gene <- df_merged %>%
  mutate(
    confidence_level = case_when(
      structure_id %in% df_merged_selected$structure_id ~ "2reps",
      
      ((fdr_rep1 < 0.1 & log2mfc_rep1 > 0) |
         (fdr_rep2 < 0.1 & log2mfc_rep2 > 0)) &
        !(structure_id %in% df_merged_selected$structure_id) ~ "1rep",
      
      TRUE ~ "0rep"
    ),
    confidence_rank = case_when(
      confidence_level == "2reps" ~ 3,
      confidence_level == "1rep"  ~ 2,
      confidence_level == "0rep"  ~ 1
    )
  ) %>%
  group_by(gene_ID_rep1) %>%
  arrange(desc(confidence_rank), desc(log2mfc_rep1), desc(log2mfc_rep2), .by_group = TRUE) %>%
  dplyr::slice(1) %>%
  ungroup()

df_best_per_gene$gene_ID = df_best_per_gene$gene_ID_rep1



#3) hit was validate  (validated and passed, validated and not passed or not validated)

confirmed_gene_ids <- c(
  "FBgn0000036",
  "FBgn0000179",
  "FBgn0005596",
  "FBgn0035914",
  "FBgn0036752",
  "FBgn0039536",
  "FBgn0032911",
  "FBgn0033712",
  "FBgn0000964"
)

not_confirmed_gene_ids <- c(
  "FBgn0020637",  # low Rluc
  "FBgn0029834",  # low Rluc
  "FBgn0033667",  # no SCR
  "FBgn0051140"  # high signal in negative control
)


#4) #number of order in extension
#5) number of disorder in extension
#6) number other 
disorder_aa <- c("A", "R", "G", "Q", "E", "K", "P", "S")
order_aa    <- c("N", "C", "I", "L", "F", "V", "W", "Y")

aa_composition_second_orf <- table_for_r_with_all_sequences_with_more_info %>%
  filter(region == "second_orf") %>%
  dplyr::select(gene_ID, transcript_id, region, protein_seq) %>%
  mutate(
    protein_seq = gsub("\\*", "", protein_seq),
    protein_seq = gsub("\\s+", "", protein_seq),
    protein_seq = toupper(protein_seq)
  ) %>%
  rowwise() %>%
  mutate(
    aa_vector = list(strsplit(protein_seq, "")[[1]]),
    
    n_disorder_promoting = sum(aa_vector %in% disorder_aa),
    n_order_promoting    = sum(aa_vector %in% order_aa),
    n_other              = sum(!(aa_vector %in% c(disorder_aa, order_aa))),
    
    n_total_aa = length(aa_vector),
    
    perc_disorder_promoting = 100 * n_disorder_promoting / n_total_aa,
    perc_order_promoting    = 100 * n_order_promoting / n_total_aa,
    perc_other              = 100 * n_other / n_total_aa
  ) %>%
  ungroup() %>%
  dplyr::select(
    gene_ID,
    transcript_id,
    region,
    protein_seq,
    n_total_aa,
    n_order_promoting,
    perc_order_promoting,
    n_disorder_promoting,
    perc_disorder_promoting,
    n_other,
    perc_other
  )


##########################updated infor

row_annotation_8_and_more <- row_annotation_8_and_more %>%
  left_join(
    df_best_per_gene %>%
      dplyr::select(gene_ID, confidence_level),
    by = "gene_ID"
  )


row_annotation_8_and_more = row_annotation_8_and_more %>% mutate(validation_luciferase = 
                                                                   case_when(gene_ID %in% confirmed_gene_ids ~ "confirmed SCR",
                                                                             gene_ID %in% not_confirmed_gene_ids ~ "not confirmed SCR",
                                                                             TRUE ~ "not tested"))


row_annotation_8_and_more = row_annotation_8_and_more %>% mutate(three_method_detection = 
                                                                   case_when(gene_ID %in% three_methods_genes $gene_ID ~ "3 methods",
                                                                            
                                                                             TRUE ~ "NA"))


row_annotation_8_and_more <- row_annotation_8_and_more %>%
  left_join(
    aa_composition_second_orf %>%
      dplyr::select(
        gene_ID,
        perc_order_promoting,
        perc_disorder_promoting,
        perc_other
      ),
    by = "gene_ID"
  )



#object to construct annotation for rows, left annotation: stop codon, conserved, final score (used in atlas but not in figure 4 heatmap)





score_col_fun = colorRamp2(
  c(8,  15), 
  c("#b2abd2", "#5e3c99")
)

row_ha_one = ComplexHeatmap::HeatmapAnnotation(conserved = row_annotation_8_and_more$conserved ,
                                               TGA = row_annotation_8_and_more$stop_codon  == "TGA",
                                               TAA = row_annotation_8_and_more$stop_codon  == "TAA",
                                               TAG = row_annotation_8_and_more$stop_codon  == "TAG",
                                               final_score = row_annotation_8_and_more$final_score, 
                                               
                                               confidence_level = row_annotation_8_and_more$confidence_level,
                                               validation_luciferase = row_annotation_8_and_more$validation_luciferase,
                                               three_method_detection = row_annotation_8_and_more$three_method_detection,
                                               
                                               
                                               which = "row", col = list( conserved= c(conservation_SCR = "darkgreen", non_SCR = "white") ,
                                                                          TGA= c("TRUE" = "black", "FALSE" = "white"),
                                                                          TAA =  c("TRUE" = "grey90", "FALSE" = "white"),
                                                                          TAG =  c("TRUE" = "grey30", "FALSE" = "white"),
                                                                          final_score = score_col_fun,
                                                                          confidence_level = c("0rep" = "white",
                                                                                               "1rep" = "darkred",
                                                                                               "2reps" = "black"),
                                                                          three_method_detection = c("3 methods" = "black", "NA" = "white"),
                                                                          validation_luciferase = c("confirmed SCR" = "black",
                                                                                                    "not confirmed SCR" = "darkred",
                                                                                                    "not tested" = "white"
                                                                                                    )
                                                                          
                                                                          
                                               ), show_legend = c(FALSE, FALSE, FALSE, FALSE), annotation_name_side = "top")



# Create the heatmap legend separately
#colors for heatmap
heatmap_legend <- ComplexHeatmap::Legend(
  labels = c("Exp-SCR-", "Exp-SCR+", "Exp+SCR+"),
  legend_gp = gpar(fill = c("white", "#85c0fa",  "black")),
  at = c(1, 2, 10), nrow=1 ,
  direction = "horizontal"
)

# Create the annotation legend separately
annotation_legend <- ComplexHeatmap::Legend(
  labels = c("bodies", "early_embryo", "heads", "larvae", "late_embryo", 
             "mid_embryo", "oocyte", "ovaries", "pupae", "S2_cells"),
  legend_gp = gpar(fill = c("#a6cee3", "#1f78b4", "#33a02c", "#6a3d9a", "#ff7f00", 
                            "#b2df8a", "#cab2d6", "#fdbf6f", "#ffff99", "#999999")),
  title = "Sample type (columns)",
  direction = "horizontal", nrow=1 
)

# Pack the legends into a single object
legends <- ComplexHeatmap::packLegend(heatmap_legend, annotation_legend, direction = "vertical")


#heatmap construction

#this is the right one
pdf(GetoptLong::qq("output/fig4_heatmap_optionB_greys.pdf"), width = 13, height = 10)
p_RT_rate_expression <- ComplexHeatmap::Heatmap(
  matirx_for_heatmap_8_and_more,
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
  left_annotation = row_ha_one,
  right_annotation = right_ann_combined,
  width = hm_body_width,
  heatmap_legend_param = list(
    legend_direction = "horizontal", title = "", at = c(1,2,10),nrow = 1,
    labels = c("Exp-SCR-", "Exp+SCR-", "Exp+SCR+"))
)

ComplexHeatmap::draw(p_RT_rate_expression,
                     heatmap_legend_side = "bottom",
                     annotation_legend_side = "top")

dev.off()

