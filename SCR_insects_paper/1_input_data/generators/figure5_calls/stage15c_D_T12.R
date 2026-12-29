#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage15_length_GAM_uniform_filter/stage15c_D_T12.R; changed: file paths, and left out: the draft heatmap. Run by run.sh (from <out>/work).
# Stage 15c (EXPLORATORY): author-chosen gene set = config D (length GAM, >= 2 samples) restricted to tiers T1/T2, plus validated genes of any tier. Stage 13 clustering.
suppressPackageStartupMessages({ library(data.table); library(ComplexHeatmap); library(dendextend); library(grid) })
OUT <- "chain/fig5_stage15_length_GAM_uniform_filter"; rd <- function(f) fread(file.path(OUT, "tables", f)); wr <- function(x, f) fwrite(x, file.path(OUT, "tables", f), sep = "\t"); K <- 7
g <- rd("gene_metadata.tsv"); sm <- rd("sample_metadata.tsv"); S <- rd("matrix_state_lenGAM.tsv.gz"); M <- as.matrix(S[, -1]); rownames(M) <- S$gene_ID
stopifnot(identical(S$gene_ID, g$gene_ID), identical(colnames(M), sm$library))
keep <- g$in_D & (g$tier %in% c("T1", "T2") | g$validated); x <- M[keep, ]; gg <- g[keep]
raw6 <- read.table("inputs/figures/fig5_work_k7s4_SELML_sepnorm_annot/upstream/matirx_for_heatmap_8_and_more_version2.tsv", check.names = FALSE)
hcc <- hclust(dist(t(as.matrix(raw6))), "ward.D2"); stopifnot(identical(colnames(raw6), colnames(M)))
scr <- ifelse(x >= 4, 2, ifelse(x == 3, 0, NA_real_)); d <- dist(cbind((x >= 2) * 1, scr)); stopifnot(!anyNA(d)); hc <- hclust(d, "ward.D2")
cl <- dendextend::cutree(hc, k = K, order_clusters_as_data = FALSE)[rownames(x)]; cl <- setNames(as.integer(cl), rownames(x))
cl <- setNames(match(cl, unique(cl[hc$order])), names(cl))                      # numbered top to bottom as drawn
cat_of <- setNames(sm$category, sm$library)
cs <- rbindlist(lapply(1:K, function(k) { i <- cl == k; y <- x[i, , drop = FALSE]; k_ <- gg[i]
  prof <- sapply(sort(unique(cat_of)), function(ct) { z <- y[, cat_of == ct, drop = FALSE]; a <- sum(z >= 3); if (a < 20) NA_real_ else round(sum(z >= 4) / a, 2) })   # NA: < 20 assessable cells
  data.table(cluster = k, genes = sum(i), conserved_pct = round(100 * mean(k_$conserved)), T1 = sum(k_$tier == "T1"), T2 = sum(k_$tier == "T2"),
    expressed = round(mean(y >= 2), 2), detected_of_assessable = round(sum(y >= 4) / sum(y >= 3), 2), top_genes = paste(head(k_$symbol[order(-rowSums(y >= 4))], 8), collapse = ","), t(prof)) }))
wr(cs, "D_T12_cluster_summary.tsv"); wr(cbind(gg, cluster = cl), "D_T12_genes.tsv")
cnt <- data.table(genes = nrow(x), T1 = sum(gg$tier == "T1"), T2 = sum(gg$tier == "T2"), T3 = sum(gg$tier == "T3"), conserved = sum(gg$conserved), conserved_pct = round(100 * mean(gg$conserved), 1),
  hits_2rep = sum(gg$screen == "2reps"), hits_1rep = sum(gg$screen == "1rep"), screen_nonhits = sum(gg$screen == "0rep"), validated = sum(gg$validated), detected_cells = sum(x >= 4), expressed_cells = sum(x >= 2),
  insufficient_cells = sum(x == 2), no_detection_genes = sum(rowSums(x >= 4) == 0), shared_with_A = sum(gg$in_A), gained_vs_A = sum(!gg$in_A), lost_vs_A = sum(g$in_A & !keep))
wr(cnt, "D_T12_counts.tsv")
