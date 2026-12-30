#!/usr/bin/env Rscript
# Clusters (k = 7) of the stage 6 gene set, which stage 13 only uses to name its own draft clusters.
# The tree code of the original analysis folder's workflow/analysis/fig5_scr_calls/fig5_stage6_tier_filter/stage6_prepare.R; GO terms and the tables of the
# draft figure are left out. The matrix is read from c_full_prefilter.rds with the stage 6 gene list (= upstream_tier_filter.R l.578),
# and only the two columns that are read later (gene_ID, cluster) are written.
S6 <- "chain/fig5_stage6_tier_filter"; K <- 7
cf <- readRDS(file.path(S6, "work/upstream_full/c_full_prefilter.rds")); m <- cf[rownames(cf) %in% readLines(file.path(S6, "work/keep_cds_ids.txt")), ]
stopifnot(all(m %in% c(1, 2, 10)))
feat <- cbind(expressed = (m != 1) * 1, scr = (m == 10) * 2)
hc <- hclust(dist(feat), "ward.D2")
disp <- dendextend::cutree(hc, k = K, order_clusters_as_data = FALSE)[rownames(m)]
stopifnot(identical(as.vector(rle(as.vector(disp[hc$order]))$values), seq_len(K)))
g <- read.delim(file.path(S6, "tables/candidate_gene_inclusion_full_matrix.tsv"))
write.table(data.frame(gene_ID = g$gene_ID[match(rownames(m), g$cds_id)], cluster = as.integer(disp)),
            file.path(S6, "tables/tier_library_SCR4_7_gene_assignments.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("stage 6 gene set:", nrow(m), "genes\n")
