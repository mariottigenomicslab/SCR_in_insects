# Suppl. Fig. S47: stability of the 8 Figure 5 clusters after label noise (needs Figure 5 step 1). Copy of
# workflow/figures/fig5/fig5_two_block/5_S52_stability.R (paths only; file names keep "S52").
# Usage: Rscript --vanilla s52_cluster_noise_stability_page.R <out_dir> <tag> <calls> <figure5_two_block_tables>
suppressMessages({library(data.table); library(ggplot2)})
a <- commandArgs(TRUE); stopifnot(length(a) == 4); out <- a[1]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
D <- a[3]
S <- fread(file.path(D, "matrix_state_lenGAM.tsv.gz")); M <- as.matrix(S[, -1]); rownames(M) <- S$gene_ID
cl <- fread(file.path(a[4], "k2k6_gene_clusters.tsv")); ids <- fread(file.path(D, "genes_fig5.tsv"))$gene_ID
noise <- function(m, p) { i <- which(runif(length(m)) < p); to <- list(`1` = 2, `2` = c(1, 10), `3` = 10, `10` = 3); m[i] <- vapply(m[i], function(v) { z <- to[[as.character(v)]]; z[sample.int(length(z), 1)] }, numeric(1)); m }
set.seed(123); res <- list()
for (b in c("restricted", "broad")) { i <- ids[ids %in% cl$gene_ID[cl$block == b]]; X <- M[i, ]; X[X >= 4] <- 10; storage.mode(X) <- "double"
  z <- as.integer(sub("C", "", cl$cluster[match(i, cl$gene_ID)])); K <- length(unique(z))
  stopifnot(nrow(unique(data.table(z, cutree(hclust(dist(X), "ward.D2"), K)))) == K)   # unperturbed tree reproduces the Fig. 5 clusters
  for (p in seq(0, .69, .03)) for (r in 1:10) { y <- cutree(hclust(dist(noise(X, p)), "ward.D2"), K); tab <- table(z, y)
    res[[length(res) + 1]] <- data.table(noise_level = p, replicate = r, cluster = as.integer(rownames(tab)), n_genes = as.vector(rowSums(tab)), stability = apply(tab, 1, max) / rowSums(tab)) } }
res <- rbindlist(res); fwrite(res, file.path(out, "S52_stability.tsv"), sep = "\t")
sumr <- res[noise_level %in% c(.03, .06, .09, .3, .6), .(median_stability = round(median(stability), 3)), by = .(cluster, n_genes, noise_level)][order(noise_level, cluster)]
fwrite(sumr, file.path(out, "S52_summary.tsv"), sep = "\t"); print(dcast(sumr, cluster + n_genes ~ noise_level, value.var = "median_stability"))
lab <- res[, .(l = sprintf("%d (n=%d)", cluster[1], n_genes[1])), by = cluster]; lab <- setNames(lab$l, lab$cluster)
p <- ggplot(res, aes(noise_level * 100, stability)) + geom_boxplot(aes(group = noise_level), width = 2, outlier.alpha = .25) + facet_wrap(~cluster, ncol = 4, labeller = labeller(cluster = function(z) lab[z])) +
  labs(x = "Noise level (% of matrix values changed)", y = "Cluster stability (best-match overlap)") + theme_classic(base_size = 14) + theme(strip.background = element_rect(fill = "grey95", colour = NA), strip.text = element_text(face = "bold"))
ggsave(file.path(out, paste0("S52_", a[2], ".pdf")), p, width = 10, height = 6, device = cairo_pdf); ggsave(file.path(out, paste0("S52_", a[2], ".png")), p, width = 10, height = 6, dpi = 150)
