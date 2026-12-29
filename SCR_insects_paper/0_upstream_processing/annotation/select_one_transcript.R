# C02 - one transcript per gene (bioRxiv v1, FAITHFUL extraction).
#
# Source: selection_one_transcript_per_gene.Rmd, chunks at lines 174-622
#   (extracted from the authors' notebook;
#   the earlier chunk at lines 1-173 writes the older, non-"version_2" list).
# Changes: behaviour-preserving refactor only. Hard-coded paths -> arguments;
#   interactive length()/View() calls and the unused library() calls removed;
#   step counts written to a log. Logic, order and quirks kept, including:
#   - coordinates_stops$V5 is overwritten with V4 (so "+" strand uses the max
#     START of the last 3 nt; equivalent for stops inside one exon);
#   - criteria order within APPRIS / non-APPRIS sets: max mean FPKM (main ORF),
#     then longest mRNA, then longest mRNA - CDS, then first row per gene (D7).
#
# Usage: Rscript --vanilla select_one_transcript.R <inputs_dir> <derived_dir> \
#          <cds_tx_gene_tsv> <genes_with_stop_in_cds_tsv> <out_tsv>
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(DGEobj.utils)
})
a_ <- commandArgs(trailingOnly = TRUE)
IN <- a_[1]; DER <- a_[2]; CDS_TX <- a_[3]; STOP_IN_CDS <- a_[4]; OUT <- a_[5]
log_step <- function(label, df) {
  cat(sprintf("%-55s genes=%6d transcripts=%6d\n", label,
              length(unique(df$gene_ID)), length(unique(df$transcript_id))))
}

## parse featureCounts table (all transcripts)
all_gene_counts_CDS_feature_counts <- read.delim(file.path(IN, "all_gene_counts_CDS_feature_counts_all_transcripts.tsv"))
gene_counts_CDS <- all_gene_counts_CDS_feature_counts
gene_counts_CDS <- gene_counts_CDS[, -c(2,3,4,5)]
gene_counts_CDS <- gene_counts_CDS %>% separate(cds_id, c("transcript", "orf", "orf_word"), sep = "_")
gene_counts_CDS$transcript_id = gene_counts_CDS$transcript
gene_counts_CDS <- gene_counts_CDS %>% unite(Orf, c("orf", "orf_word"), sep = "_")
gene_counts_CDS$orf <- gene_counts_CDS$Orf
gene_counts_CDS <- gene_counts_CDS %>% unite(cds_id, c("transcript", "Orf"), sep = "_")
only_samples_name <- colnames(gene_counts_CDS)[3:126]
CDS_tx <- read.delim(CDS_TX, header = FALSE)
colnames(CDS_tx) <- c("transcript_id", "gene_ID", "CDS_length")
CDS_tx <- CDS_tx[, -3]
gene_counts_CDS <- merge(gene_counts_CDS, CDS_tx, "transcript_id")
gene_counts_CDS <- gene_counts_CDS[, c("transcript_id", "cds_id", "orf", "gene_ID", "length", only_samples_name)]
gene_counts_CDS_main_and_second <- gene_counts_CDS
gene_counts_CDS <- gene_counts_CDS[gene_counts_CDS$orf == "main_orf",]
log_step("0 featureCounts main ORF (all transcripts)", gene_counts_CDS)

## 1. transcripts with both 3'UTR and 5'UTR
utr3 <- read.table(file.path(DER, "3utrs_length"), quote = "\"", comment.char = "")
colnames(utr3) <- c("utr_length", "transcript_id")
utr5 <- read.table(file.path(DER, "5utr_length"), quote = "\"", comment.char = "")
colnames(utr5) <- c("utr_length", "transcript_id")
gene_counts_CDS <- gene_counts_CDS[gene_counts_CDS$transcript_id %in% as.character(utr3$transcript_id) &
                                   gene_counts_CDS$transcript_id %in% as.character(utr5$transcript_id), ]
log_step("1 with 3'UTR and 5'UTR", gene_counts_CDS)

## 2. no stop codon inside the CDS
sic <- as.data.frame(read.delim(STOP_IN_CDS, header = FALSE))
colnames(sic)[1:4] <- c("transcript.ID", "Gene.ID", "CDS_length", "Stop_position")
sic <- sic[!duplicated(sic$transcript.ID), ]
gc2 <- gene_counts_CDS[!(gene_counts_CDS$transcript_id %in% as.character(sic$transcript.ID)), ]
log_step("2 no stop codon in CDS", gc2)

## 3. stop codon closest to the 3' end of the gene
coordinates_stops <- read.delim(file.path(DER, "last_three_nt.gtf"), header = FALSE)
colnames(coordinates_stops)[9] <- "gene_id"
colnames(coordinates_stops)[10] <- "transcript_id"
mg <- read.delim(file.path(IN, "main_orf_CDS_5.57_corrected_changed_gene_id_with_merged.gtf"), header = FALSE)
a <- separate(mg, "V9", into = c("gene", "transcript"), sep = ";")
b <- separate(a, "transcript", into = c("trash1", "trash2", "cds_id"), sep = " ")
b <- separate(b, "cds_id", into = c("transcript_id", "trash3", "trash4"), sep = "_")
b <- separate(b, "gene", into = c("gene_id", "gene_ID"), sep = " ")
transcript_gene_ID <- b[, c("transcript_id", "gene_ID")]
coordinates_stops <- merge(coordinates_stops, transcript_gene_ID, "transcript_id")
coordinates_stops <- coordinates_stops[coordinates_stops$transcript_id %in% unique(as.character(gc2$transcript_id)), ]
coordinates_stops$V5 <- as.numeric(coordinates_stops$V5)
coordinates_stops$V5 <- as.numeric(coordinates_stops$V4)   # original quirk, kept
temp1 <- coordinates_stops[coordinates_stops$V7 == "+", ]
temp1 <- temp1 %>% group_by(gene_ID) %>% filter(V5 == max(V5))
temp2 <- coordinates_stops[coordinates_stops$V7 == "-", ]
temp2 <- temp2 %>% group_by(gene_ID) %>% filter(V4 == min(V4))
temp <- rbind(temp1, temp2)
gc3 <- gc2[(gc2$transcript_id %in% unique(as.character(temp$transcript_id))), ]
log_step("3 most downstream stop codon", gc3)

## 4. APPRIS principal isoforms
appris <- read.delim(file.path(IN, "appris_transcripts_data_Dmel.txt"), header = FALSE)
colnames(appris) <- c("gene_symbol", "gene_ID", "transcript_id", "trash", "type_isoform")
appris <- appris[grep("PRINCIPAL", appris$type_isoform), ]
A_tx <- unique(as.character(appris$transcript_id)); A_g <- unique(as.character(appris$gene_ID))
g_appris_gene_id <- gc3[gc3$gene_ID %in% A_g, ]
g_tx_gene <- gc3[gc3$transcript_id %in% A_tx & gc3$gene_ID %in% A_g, ]
g_other_other <- gc3[!(gc3$gene_ID %in% A_g) & !(gc3$transcript_id %in% A_tx), ]
g_other_same_gene <- gc3[(gc3$gene_ID %in% A_g) & !(gc3$transcript_id %in% A_tx), ]
g_same_tx_other_gene <- gc3[!(gc3$gene_ID %in% A_g) & (gc3$transcript_id %in% A_tx), ]
genes_partial <- intersect(g_tx_gene$gene_ID, g_other_same_gene$gene_ID)
in_appris <- rbind(g_tx_gene, g_appris_gene_id[!(g_appris_gene_id$gene_ID %in% genes_partial), ], g_same_tx_other_gene)
in_appris <- in_appris[!duplicated(in_appris[c(1, 4)]), ]
not_in_appris <- rbind(g_other_other[!(g_other_other$gene_ID %in% in_appris$gene_ID), ])
log_step("4a APPRIS set", in_appris)
log_step("4b non-APPRIS set", not_in_appris)

mrna_length <- read.table(file.path(DER, "mrna_length"), quote = "\"", comment.char = "")
colnames(mrna_length) <- c("mrna_length", "transcript_id")

## 5-8. within each set: max mean FPKM (main ORF) -> longest mRNA -> longest mRNA-CDS -> first
pick_one <- function(df, label) {
  df <- merge(df, mrna_length, "transcript_id")
  df <- df[, c("transcript_id", "cds_id", "orf", "gene_ID", "length", "mrna_length", only_samples_name)]
  gene_length <- df$length
  m <- df; rownames(m) <- m$cds_id; m <- m[, -c(1:6)]
  m <- convertCounts(as.matrix(m), unit = "fpkm", geneLength = gene_length, log = FALSE)
  m <- as.data.frame(m); m$cds_id <- rownames(m)
  df <- merge(df[, c(1:6)], m, "cds_id")
  df$mean_coverage_across_samples <- apply(X = df[, -c(1:6)], MARGIN = 1, FUN = mean, na.rm = TRUE)
  df <- df[, c("transcript_id", "cds_id", "orf", "gene_ID", "length", "mrna_length",
               "mean_coverage_across_samples", only_samples_name)]
  temp <- df[df$orf == "main_orf", ]
  temp <- temp %>% group_by(gene_ID, orf) %>% filter(mean_coverage_across_samples == max(mean_coverage_across_samples))
  log_step(paste(label, "5 max mean FPKM"), temp)
  temp <- temp %>% group_by(gene_ID, orf) %>% filter(mrna_length == max(mrna_length))
  log_step(paste(label, "6 longest mRNA"), temp)
  temp <- temp %>% group_by(gene_ID, orf) %>% filter(mrna_length - length == max(mrna_length - length))
  log_step(paste(label, "7 longest mRNA - CDS"), temp)
  temp <- temp[!duplicated(temp$gene_ID), ]
  log_step(paste(label, "8 first per gene"), temp)
  df[df$transcript_id %in% temp$transcript_id, ]
}
one_appris <- pick_one(in_appris, "APPRIS")
one_other <- pick_one(not_in_appris, "non-APPRIS")

## final list (main + second ORF rows of the chosen transcript, raw counts)
g1 <- rbind(one_appris, one_other)
temp <- g1[g1$orf == "main_orf", ]
temp <- temp[!duplicated(temp$gene_ID), ]
final <- gene_counts_CDS_main_and_second[gene_counts_CDS_main_and_second$transcript_id %in% temp$transcript_id, ]
final <- final[!duplicated(final$cds_id), ]
log_step("9 final (main ORF genes)", final[final$orf == "main_orf", ])
write.table(final, OUT)
