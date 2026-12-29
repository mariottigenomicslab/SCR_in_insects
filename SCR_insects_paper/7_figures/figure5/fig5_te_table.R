# =============================================================================
# Fig. 5 expression violins: input table TE_with_SCR.tsv (per gene x paired Ribo/RNA sample: main-ORF TMM-FPKM, per-sample
# SCR call, tier, Ward cluster).
# Provenance: lines 3577-3767 of TE_calculation.R (the authors' original analysis script, not part of this release) (2026-06-03, md5 d5d13ae35a44014f5d92ac7a0eb1b253),
# copied with user approval 2026-12-02. That block wrote no file (saved interactively; Likely) and used three objects of
# the interactive session that the clustering step writes to files:
#   RT_rate_across_samples      = matirx_for_heatmap_8_and_more_version2.tsv (1 = not expressed, 2 = no SCR, 10 = SCR)
#   all_clusters_table          = cluster_table_new_version.csv (cutree k = 8 of the heatmap's row clustering)
#   three_models_..._version2   = the T3 table + tier_group from final_score (12/8/4), as in fig5_upstream_clustering.R
# Changes (behaviour-preserving): input paths are arguments; the result is written to a file; length_three_utr /
# length_five_utr (merged interactively, source not found; transcript-constant grouping labels only) are carried over by
# transcript from a reference TE table when given (NA otherwise).
# Usage: Rscript --vanilla fig5_te_table.R <counts.tsv> <metadata.tsv> <CDS_lengths.tsv> <heatmap_matrix.tsv>
#          <cluster_table.csv> <T3.tsv> <out.tsv> [<reference TE_with_SCR.tsv for the UTR columns>]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(tibble); library(DGEobj.utils) })
FIG5_TB <- as.numeric(strsplit(Sys.getenv("FIG5_TIER_BOUNDARIES", "12,8,4"), ",")[[1]]); stopifnot(length(FIG5_TB) == 3)   # tier boundaries (default = published 12/8/4; V05: 12,9,6)
a <- commandArgs(TRUE)
RT_rate_across_samples <- read.csv(a[4], sep = "", stringsAsFactors = FALSE, check.names = FALSE)
all_clusters_table <- read.delim(a[5], stringsAsFactors = FALSE)
three_models_joint_Jungreis_with_col_names_version2 <- read.delim(a[6], stringsAsFactors = FALSE) %>%
  mutate(tier_group = case_when(final_score >= FIG5_TB[1] ~ "tier1", final_score >= FIG5_TB[2] ~ "tier2", final_score >= FIG5_TB[3] ~ "tier3", TRUE ~ "tier4"))
# ---- original lines 3577-3767 (paths -> arguments) ----
metadata_table <- read.delim(a[2])

metadata_table_ribo = metadata_table[metadata_table$Library.type == "ribo", ]

metadata_table_for_TE <- metadata_table[!is.na(metadata_table$group_TE) & !( metadata_table$group_TE %in% c(19,20,21,56:61)), ]
order_col2 <- as.character(metadata_table_for_TE$name_in_gene_counts)

gene_counts_CDS <- read.delim(a[1], stringsAsFactors=FALSE)

gene_counts_CDS <- gene_counts_CDS[, -c(2,3,4,5)]

gene_counts_CDS <- gene_counts_CDS %>% separate(cds_id, c("transcript", "orf", "orf_word"), sep = "_")
gene_counts_CDS$transcript_id = gene_counts_CDS$transcript
gene_counts_CDS <- gene_counts_CDS %>% unite(Orf, c("orf", "orf_word"), sep = "_")
gene_counts_CDS$orf <- gene_counts_CDS$Orf
gene_counts_CDS <- gene_counts_CDS %>% unite(cds_id, c("transcript", "Orf"), sep = "_")


CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016 <- read.delim(a[3], header=FALSE)
colnames(CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016) <- c("transcript_id", "gene_ID", "CDS_length")
CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016 <- CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016[,-3]


gene_counts_CDS <- merge(gene_counts_CDS, CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016, "transcript_id")



gene_counts_CDS <- gene_counts_CDS[, c("transcript_id", "cds_id", "orf", "gene_ID", "length", order_col2)]




vector_of_tables <- c("gene_counts_CDS")


for (var_table_name in vector_of_tables){
  #gene_counts data.frame preparation
  var_table <- get(var_table_name)
  rownames(var_table) <- var_table$cds_id
  second_orf_coverage_main_orf <- var_table[var_table$orf == "second_orf",]
  rownames(second_orf_coverage_main_orf) <- second_orf_coverage_main_orf$transcript_id
  second_orf_coverage_main_orf<- second_orf_coverage_main_orf[,-c(1:4)]
  #threshold for length of second orf > 15nt
  second_orf_coverage_main_orf <- second_orf_coverage_main_orf[second_orf_coverage_main_orf$length > 15, ]
  print(paste0("after filtering out transcripts with the short second_orf (less than 15 nt) there are ", length(unique(rownames(second_orf_coverage_main_orf))), " transcripts left"))
  second_orf_coverage_main_orf<- second_orf_coverage_main_orf[,-c(1)]
  second_orf_coverage_main_orf <- second_orf_coverage_main_orf[,order_col2]
  
  #threshold for the coverage of second orf (> 1 read in at least 1 samples out of 72)
  keep_2 <- rowSums(second_orf_coverage_main_orf>0) >= 1
  
  keep_2 <- rownames(second_orf_coverage_main_orf[keep_2,])
  print(paste0("after filtering out transcripts with the low coverage of second_orf ( non zeros at least in 4 samples) there are ", length(unique(keep_2 )), " transcripts left"))
  var_table <-  var_table[var_table$transcript_id %in% keep_2,]   
  
  
  
  
  non_counts_info <- var_table[, c(1, 2:5)]
  gene_length <- non_counts_info$length
  
  #only matrix
  var_table <- var_table[, -c(1, 2:5)]
  #here selection for ribo
  var_table <- var_table[, order_col2]
  #zero here is equivalent to -2.484057000
  
  # FIG5_TE_NORM (sensitivity test, 2026-12-07): joint = as published (default); separate = TMM within Ribo-seq and within RNA-seq; none = FPKM
  te_norm <- Sys.getenv("FIG5_TE_NORM", "joint"); stopifnot(te_norm %in% c("joint", "separate", "none"))
  fpkm <- function(m, nz) convertCounts(m, unit = "fpkm", geneLength = gene_length, log = FALSE, normalize = nz)
  if (te_norm == "separate") {
    lt <- metadata_table_for_TE$Library.type[match(colnames(var_table), metadata_table_for_TE$name_in_gene_counts)]; stopifnot(!anyNA(lt))
    var_table_fpkm_RLE <- do.call(cbind, lapply(split(colnames(var_table), lt), function(k) fpkm(as.matrix(var_table[, k]), "tmm")))[, colnames(var_table)]
  } else var_table_fpkm_RLE <- fpkm(as.matrix(var_table), if (te_norm == "joint") "tmm" else "none")
  
  
  var_table_fpkm_RLE<- as.data.frame(var_table_fpkm_RLE)
  var_table_fpkm_RLE$cds_id <- rownames(var_table_fpkm_RLE)
  
  
}

var_table_fpkm_RLE <- reshape2::melt(var_table_fpkm_RLE)
colnames(var_table_fpkm_RLE) <- c("cds_id", "name_in_gene_counts", "expression")
var_table_fpkm_RLE <- merge(var_table_fpkm_RLE, metadata_table_for_TE, "name_in_gene_counts")
var_table_fpkm_RLE <- merge(var_table_fpkm_RLE, non_counts_info, "cds_id")


var_table_fpkm_RLE$orf <- as.factor(var_table_fpkm_RLE$orf)
var_table_fpkm_RLE$name_in_gene_counts <- as.factor(var_table_fpkm_RLE$name_in_gene_counts)
var_table_fpkm_RLE$expression <- as.numeric(var_table_fpkm_RLE$expression)


FPKM <- var_table_fpkm_RLE

FPKM <- FPKM[FPKM$orf == "main_orf", ]





FPKM_temp <- FPKM %>%
  group_by(group_TE, transcript_id, gene_ID) %>%
  summarise(
    ribo_expr = expression[Library.type == "ribo"],
    ribo_sample = Custom.file.name[Library.type == "ribo"],
    
    rna_expr  = expression[Library.type == "rna"],
    rna_sample = Custom.file.name[Library.type == "rna"],
    
    TE = ribo_expr / rna_expr,
    .groups = "drop"
  ) %>%
  drop_na(TE)



FPKM_temp<-na.omit(FPKM_temp)

FPKM_temp[FPKM_temp == Inf] <- 1

colnames(FPKM_temp)[5] = "sample"

SCR_table <-RT_rate_across_samples %>%
  as.data.frame() %>%
  rownames_to_column("cds_id") %>%
  pivot_longer(-cds_id,
               names_to = "sample",
               values_to = "SCR_detected")


SCR_table <- SCR_table %>%
  mutate(transcript_id = sub("_second_orf$", "", cds_id))




TE_with_SCR <-merge(FPKM_temp, SCR_table, by = c("transcript_id","sample"))


TE_with_SCR <- TE_with_SCR %>%
  mutate(SCR_detected = coalesce(SCR_detected, 1))



TE_with_SCR = merge(TE_with_SCR , three_models_joint_Jungreis_with_col_names_version2[, c("gene_ID", "tier_group")], "gene_ID", all.x = TRUE)

TE_with_SCR = TE_with_SCR %>% mutate (tier_group = case_when(is.na(tier_group) ~ "non\nSCR",
                                                             TRUE ~ tier_group))
TE_with_SCR $tier_group = factor(TE_with_SCR $tier_group, levels =c("tier1","tier2","tier3","tier4", "non\nSCR") )



TE_with_SCR = TE_with_SCR %>% mutate(SCR_group = case_when(SCR_detected == 1~"nExp",
                                                           SCR_detected == 2~"nSCR",
                                                           SCR_detected == 10~ "SCR"))

TE_with_SCR $SCR_group = factor(TE_with_SCR $SCR_group, levels = c("SCR", "nSCR", "nExp"))

TE_with_SCR = TE_with_SCR[TE_with_SCR$SCR_detected != 1, ]

TE_with_SCR$SCR_group_tier = interaction (TE_with_SCR$tier_group, TE_with_SCR$SCR_group)
TE_with_SCR$SCR_group_tier = factor(TE_with_SCR$SCR_group_tier, levels = c("tier1.SCR",
                                                                           "tier1.nSCR",
                                                                           "tier1.nExp",
                                                                           "tier2.SCR",
                                                                           "tier2.nSCR",
                                                                           "tier2.nExp"))

TE_with_SCR$final_score_group =  TE_with_SCR$SCR_group_tier 

TE_with_SCR = merge(TE_with_SCR, all_clusters_table[, c("gene_ID", "all_clusters_table")], "gene_ID", all.x = TRUE)


TE_with_SCR$SCR_group_cluster = interaction (TE_with_SCR$all_clusters_table, TE_with_SCR$SCR_group)
TE_with_SCR$SCR_group_cluster = factor(TE_with_SCR$SCR_group_cluster, levels = c("1.SCR",
                                                                           "1.nSCR",
                                                                           "2.SCR",
                                                                           "2.nSCR",
                                                                           "3.SCR",
                                                                           "3.nSCR",
                                                                           "4.SCR",
                                                                           "4.nSCR",
                                                                           "5.SCR",
                                                                           "5.nSCR",
                                                                           "6.SCR",
                                                                           "6.nSCR",
                                                                           "7.SCR",
                                                                           "7.nSCR",
                                                                           "8.SCR",
                                                                           "8.nSCR"))

TE_with_SCR$final_score_group =  TE_with_SCR$SCR_group_cluster
# ---- end of the original block ----
if (length(a) >= 8) {
  ref <- read.delim(a[8], stringsAsFactors = FALSE)
  u <- ref[!duplicated(ref$transcript_id), c("transcript_id", "length_three_utr", "length_five_utr")]
  TE_with_SCR <- merge(TE_with_SCR, u, "transcript_id", all.x = TRUE)
} else { TE_with_SCR$length_three_utr <- NA; TE_with_SCR$length_five_utr <- NA }
TE_with_SCR$orf <- "main_orf"   # FPKM was restricted to main_orf above (constant column of the saved table)
cols <- c("transcript_id", "gene_ID", "sample", "group_TE", "orf", "ribo_expr", "rna_expr", "rna_sample", "TE", "cds_id",
          "SCR_detected", "tier_group", "SCR_group", "SCR_group_tier", "final_score_group", "all_clusters_table",
          "SCR_group_cluster", "length_three_utr", "length_five_utr")   # column order of the saved table
TE_with_SCR <- TE_with_SCR[, c(cols, setdiff(names(TE_with_SCR), cols))]
write.table(TE_with_SCR, a[7], sep = "\t", quote = FALSE, row.names = FALSE)
cat("TE_with_SCR:", nrow(TE_with_SCR), "rows,", length(unique(TE_with_SCR$gene_ID)), "genes\n")
