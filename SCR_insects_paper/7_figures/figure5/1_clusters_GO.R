# Figure 5, step 1: two gene blocks (restricted / broad canonical translation), Ward trees cut into 2 and 6 clusters, cluster
# stability, and GO terms. Copy of the working project's workflow/figures/fig5/fig5_two_block/1_clusters_GO.R (paths only).
# Usage (from SCR_insects_paper/; called by run_figure5.sh): Rscript --vanilla 7_figures/figure5/1_clusters_GO.R <calls> <out> <up_inputs>
#   calls = per-gene x library call tables (shipped: 1_input_data/computed/figure5_calls.tar.gz)
suppressMessages({library(data.table); library(ComplexHeatmap); library(grid)})
set.seed(1)
a <- commandArgs(TRUE); stopifnot(length(a) == 3); IN <- a[1]; OUT <- a[2]
dir.create(file.path(OUT, "tables"), showWarnings = FALSE)
rdm <- function(f) { S <- fread(file.path(IN, f)); m <- as.matrix(S[, -1]); rownames(m) <- S$gene_ID; m }
M <- rdm("matrix_state_lenGAM.tsv.gz"); EX <- rdm("matrix_expected_reads.tsv.gz")
gm <- fread(file.path(IN, "gene_metadata.tsv")); sm <- fread(file.path(IN, "sample_metadata.tsv"))
gg <- gm[match(fread(file.path(IN, "genes_fig5.tsv"))$gene_ID, gene_ID)]
libs <- colnames(M); cat_of <- sm$category; stopifnot(identical(libs, sm$library), identical(libs, colnames(EX)), !anyNA(gg$gene_ID))
x <- M[gg$gene_ID, ]; X <- x; X[x >= 4] <- 10L
CATS <- c("early_embryo", "late_embryo", "heads", "bodies", "ovaries", "oocyte", "S2_cells")
broad <- rowSums(sapply(CATS, function(cc) rowMeans(x[, cat_of == cc] != 1) >= 0.5)) >= 4
ids <- list(restricted = rownames(X)[!broad], broad = rownames(X)[broad]); K <- c(restricted = 2, broad = 6)
hcr <- lapply(ids, function(i) hclust(dist(X[i, ]), "ward.D2")); hcc <- hclust(dist(t(X[ids$broad, ])), "ward.D2")
# clusters numbered C1..C8 from top to bottom as drawn
cl <- list(); off <- 0
for (b in names(ids)) { z <- cutree(hcr[[b]], K[[b]]); ord <- as.integer(unique(z[order.dendrogram(as.dendrogram(hcr[[b]]))])); cl[[b]] <- setNames(match(z, ord) + off, names(z)); off <- off + K[[b]] }
all_cl <- unlist(unname(cl))

# ---- stability: libraries resampled within category, 200 times; best-match Jaccard per cluster ----
jac <- function(a, b) sapply(sort(unique(a)), function(i) max(sapply(unique(b), function(j) sum(a == i & b == j) / sum(a == i | b == j))))
J <- lapply(names(ids), function(b) colMeans(do.call(rbind, lapply(1:200, function(r) { s <- unlist(lapply(split(seq_along(libs), cat_of), function(j) j[sample.int(length(j), length(j), TRUE)]))
  jac(cl[[b]], cutree(hclust(dist(X[ids[[b]], s]), "ward.D2"), K[[b]])) })))); J <- unlist(J)

# ---- tables: frequencies use cells with >= 3 expected reads only (defined independently of detection) ----
el <- x != 1 & !is.na(EX[gg$gene_ID, ]) & EX[gg$gene_ID, ] >= 3; det <- x >= 4
desc <- rbindlist(lapply(1:sum(K), function(k) { i <- names(all_cl)[all_cl == k]; g <- gg[match(i, gene_ID)]
  f <- sapply(CATS, function(cc) { j <- cat_of == cc; n <- sum(el[i, j]); if (n < 20) NA else round(sum((det & el)[i, j]) / n, 2) })
  data.table(cluster = paste0("C", k), block = ifelse(broad[match(i[1], rownames(x))], "broad", "restricted"), genes = length(i), stability_jaccard = round(J[[k]], 2), conserved = sum(g$conserved), validated = paste(g$symbol[g$validated], collapse = ","),
    detection_frequency = round(sum((det & el)[i, ]) / sum(el[i, ]), 2), median_samples_detected = median(rowSums(det[i, , drop = FALSE])), t(f), examples = paste(head(g$symbol[order(-rowSums(det[i, , drop = FALSE]))], 6), collapse = ",")) }))
fwrite(desc, file.path(OUT, "tables", "k2k6_cluster_summary.tsv"), sep = "\t")
ro <- unlist(lapply(names(ids), function(b) ids[[b]][order.dendrogram(as.dendrogram(hcr[[b]]))]))
fwrite(data.table(row = seq_along(ro), gene_ID = ro, symbol = gg$symbol[match(ro, gg$gene_ID)], block = ifelse(ro %in% ids$broad, "broad", "restricted"), cluster = paste0("C", all_cl[ro])), file.path(OUT, "tables", "k2k6_gene_clusters.tsv"), sep = "\t")

# ---- GO biological process, background = genes of the V06 Fig. 5 expression table (5,750; user 2026-12-11, was the V05-era table, 5,835) (enrichGO, p and q < 0.05; one term per gene list; top 3 shown) ----
suppressMessages({library(clusterProfiler); library(org.Dm.eg.db)})
universe <- unique(read.csv(file.path(a[3], "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"), sep = "")$gene_ID)
GO <- rbindlist(lapply(1:sum(K), function(k) { r <- as.data.frame(enrichGO(gene = names(all_cl)[all_cl == k], universe = as.character(universe), OrgDb = org.Dm.eg.db, keyType = "ENSEMBL", readable = TRUE, ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.05))
  if (nrow(r)) data.table(cluster = paste0("C", k), r) else NULL }))
fwrite(GO, file.path(OUT, "tables", "k2k6_GO_all_significant.tsv"), sep = "\t")
top <- GO[!duplicated(GO$geneID)][, head(.SD, 3), by = cluster]; fwrite(top, file.path(OUT, "tables", "k2k6_GO_shown.tsv"), sep = "\t")
print(top[, .(cluster, Description, Count, p.adjust = signif(p.adjust, 2))])
