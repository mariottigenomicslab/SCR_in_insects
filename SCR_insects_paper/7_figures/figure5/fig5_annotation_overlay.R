#!/usr/bin/env Rscript
# =============================================================================
# Figure 5, versions other than v1: the data-dependent "hand-made" elements of the published page, generated from the
# version's own data and drawn as one transparent page-sized overlay (figure pt 482.25 x 458.37, y from top):
#   - cluster bars with circled numbers between the row dendrogram and the heatmap (published style)
#   - genes of interest at their heatmap rows: gene list of the original code (fig5_upstream_clustering.R l.1432/1456),
#     colour and screening markers (o validated, x dismissed) from output/fig5_screening_status.tsv
#   - GO enrichment per cluster: the version's own enrichGO result (fig5_upstream_clustering.R: BP, universe = expressed
#     genes, p/q < 0.05, terms with identical gene sets collapsed), the TOP N terms by adjusted p (user 2026-12-03: top 3;
#     the published figure shows 3 terms hand-picked from 6), bracket to the cluster band
# NOT generated: the red "Cluster interpretation" inset (an interpretation of the v1 clusters, to be written by the authors).
# Row order = the heatmap's (same recovery as fig5_annotation_tracks.R: hclust ward.D2 + ComplexHeatmap row_split = 8);
# cluster bands = measured on the assembled page (fig5_cluster_labels.py "_bands").
# Usage (from the fig5_work folder): Rscript --vanilla fig5_annotation_overlay.R <placements_annotated.json> <genes_config.tsv> <top_n>
#   (placements with "_bands" and, with violins, "_vio_slots": fig5_annotated_placements.py output)
# Outputs: output/fig5_annotation_overlay.pdf, output/fig5_go_terms_top<N>.tsv, output/fig5_genes_of_interest_positions.tsv
# =============================================================================
suppressPackageStartupMessages({ library(ComplexHeatmap); library(grid); library(dplyr) })
a <- commandArgs(TRUE); plc <- jsonlite::fromJSON(a[1]); gcfg <- read.delim(a[2], comment.char = "#", stringsAsFactors = FALSE)
TOPN <- as.integer(a[3]); stopifnot(TOPN >= 1, !is.null(plc$`_bands`))
W <- 482.25; H <- 458.37
KG <- as.integer(Sys.getenv("FIG5_K_GENES", "8"))   # number of gene clusters (default published 8)
bands <- plc$`_bands`; stopifnot(nrow(bands) == KG)

# ---- row order (identical to fig5_annotation_tracks.R l.148-167) ----
mat <- read.csv("input/matirx_for_heatmap_8_and_more_version2.tsv", sep = "", stringsAsFactors = FALSE)
row_anno <- read.csv("input/row_annotation_8_and_more_version2.tsv", sep = "", stringsAsFactors = FALSE)
hc_row <- hclust(dist(mat, method = "euclidean"), method = "ward.D2")
dummy <- matrix(seq_len(nrow(mat)), ncol = 1); rownames(dummy) <- row_anno$gene_ID
ht <- Heatmap(dummy, cluster_rows = hc_row, cluster_columns = FALSE, row_split = KG, row_gap = unit(2, "mm"), show_row_names = FALSE,
              show_column_names = FALSE, show_heatmap_legend = FALSE, row_title = NULL, column_title = NULL)
pdf(NULL); rol <- row_order(draw(ht)); dev.off()
pct <- read.delim("output/fig4_combined_left_annotations_v38_thicker_medians_score_black_cluster_pct.tsv")
stopifnot(length(rol) == KG, all(lengths(rol) == pct$n_genes))
# slice -> cluster id of the upstream table (GO terms are indexed by it)
cid <- sapply(rol, function(ix) { u <- unique(row_anno$all_clusters_table[ix]); stopifnot(length(u) == 1); u })
pos <- bind_rows(lapply(seq_along(rol), function(s) { ix <- rol[[s]]; n <- length(ix); b <- bands[s, ]
  data.frame(slice = s, cluster_id = cid[s], gene_ID = row_anno$gene_ID[ix], symbol = row_anno$symbol[ix], y = b[1] + (seq_len(n) - .5) * (b[2] - b[1]) / n) }))

# ---- genes of interest ----
g <- pos %>% filter(tolower(symbol) %in% tolower(gcfg$symbol)) %>% arrange(y)
# colour and markers from the data (fig5_annotation_tracks.R): blue = significant in both screen replicates (legend
# "significant 2rep"); o / x = the authors' confirmed / not confirmed reporter lists. Markers are drawn for every such gene.
scr <- read.delim("output/fig5_screening_status.tsv", stringsAsFactors = FALSE)
g$colour <- ifelse(g$gene_ID %in% scr$gene_ID[scr$confidence_level %in% "2reps"], "blue", "black")
mark <- pos %>% inner_join(scr %>% filter(validation_luciferase != "not tested") %>% distinct(gene_ID, validation_luciferase), by = "gene_ID") %>%
  mutate(marker = ifelse(validation_luciferase == "confirmed SCR", "o", "x"))
g$label_y <- g$y; GAP <- 7.2                                       # de-overlap labels (pt), keep order
for (i in seq_len(nrow(g))[-1]) g$label_y[i] <- max(g$label_y[i], g$label_y[i - 1] + GAP)
if (nrow(g)) { sh <- mean(g$y) - mean(g$label_y); g$label_y <- g$label_y + sh
  for (i in seq_len(nrow(g))[-1]) g$label_y[i] <- max(g$label_y[i], g$label_y[i - 1] + GAP) }
write.table(g, "output/fig5_genes_of_interest_positions.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
missing <- setdiff(tolower(gcfg$symbol), tolower(g$symbol))

# ---- GO terms: top N per cluster by adjusted p ----
go <- read.csv("upstream/terms_for_heatmap.csv", stringsAsFactors = FALSE)
gt <- go %>% group_by(cluster) %>% arrange(p.adjust, pvalue, .by_group = TRUE) %>% slice_head(n = TOPN) %>% ungroup() %>%
  mutate(slice = match(cluster, cid))
stopifnot(!anyNA(gt$slice))
write.table(gt, sprintf("output/fig5_go_terms_top%d.tsv", TOPN), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- draw ----
BLUE <- "#1F6FE5"; GREY <- "#CFCFCF"
pdf("output/fig5_annotation_overlay.pdf", width = W / 72, height = H / 72, bg = "transparent", family = "Helvetica", useDingbats = FALSE)
pushViewport(viewport(xscale = c(0, W), yscale = c(H, 0)))
nu <- function(v) unit(v, "native")
# middle part of the sample-category legend arrow (the published one crosses the column dendrogram, which is data)
grid.bezier(nu(c(31.3, 35, 50, 69.5)), nu(c(49.8, 45.2, 46, 43.4)), gp = gpar(col = "#93251E", lwd = .9))
# 'Genes' axis label and nuclease legend (only the nucleases present among this version's samples)
grid.text("Genes", nu(2.4), nu(256), rot = 90, gp = gpar(fontsize = 6.6, fontface = "bold"))
nuc <- intersect(c("MNase", "RNAseI", "T1"), read.csv("input/col_annotation_8_and_more_version2.tsv", sep = "")$nuclease)
ncol_ <- c(MNase = "#EDEDED", RNAseI = "black", T1 = "#9E9E9E"); nlab <- c(MNase = "MNase", RNAseI = "RNase I", T1 = "T1")
bw <- 41 + 33 * length(nuc)
grid.roundrect(nu(31.8 + bw / 2), nu(450.6), unit(bw, "bigpts"), unit(10.4, "bigpts"), r = unit(3, "bigpts"), gp = gpar(fill = NA, lwd = .7))
grid.text("Nuclease", nu(35), nu(450.7), just = "left", gp = gpar(fontsize = 6.6, fontface = "bold"))
for (i in seq_along(nuc)) { x <- 66.5 + 33 * (i - 1)
  grid.rect(nu(x), nu(450.6), unit(7, "native"), unit(7, "native"), just = "left", gp = gpar(fill = ncol_[[nuc[i]]], col = NA))
  grid.text(nlab[[nuc[i]]], nu(x + 8.5), nu(450.7), just = "left", gp = gpar(fontsize = 6.6)) }
grid.bezier(nu(c(24.5, 23.5, 25.5, 29.8)), nu(c(442.6, 447.5, 450.5, 450.8)), gp = gpar(col = "#93251E", fill = "#93251E", lwd = .9),
            arrow = arrow(length = unit(1.1, "mm"), type = "closed", angle = 20))
# cluster bars + circled numbers (x 22.9-31.3)
for (s in seq_len(KG)) { b <- bands[s, ]; grid.rect(nu(27.1), nu(mean(b)), unit(8.2, "native"), unit(b[2] - b[1], "native"), gp = gpar(fill = GREY, col = NA))
  grid.circle(nu(27.1), nu(mean(b)), unit(3.4, "native"), gp = gpar(fill = "white", col = "black", lwd = .5))
  grid.text(s, nu(27.1), nu(mean(b) + .15), gp = gpar(fontsize = 5.2)) }
# genes of interest: marker(s) at the row, connector to the label
XM <- 329.6; XC0 <- 331.4; XC1 <- 333.6; XL <- 334.6
for (i in seq_len(nrow(g))) { col <- if (g$colour[i] == "blue") BLUE else "black"
  grid.lines(nu(c(XC0, XC1, XL - .3)), nu(c(g$y[i], g$label_y[i], g$label_y[i])), gp = gpar(col = col, lwd = .5))
  grid.text(g$symbol[i], nu(XL), nu(g$label_y[i] + .2), just = "left", gp = gpar(col = col, fontsize = 7)) }
for (i in seq_len(nrow(mark))) {
  if (mark$marker[i] == "o") grid.circle(nu(XM), nu(mark$y[i]), unit(.75, "native"), gp = gpar(col = BLUE, fill = NA, lwd = .45))
  else grid.text("x", nu(XM), nu(mark$y[i] + .1), gp = gpar(col = BLUE, fontsize = 3.6)) }
write.table(mark, "output/fig5_screening_markers.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
# GO terms: bracket over the cluster band, bullets to the right
XB <- 365.2; XT <- 369.5; WRAP <- 24; LH <- 5.1; last_bottom <- -Inf   # text column 369.5-435 pt (violins from 436.6)
for (s in sort(unique(gt$slice))) { b <- bands[s, ]; terms <- gt$Description[gt$slice == s]
  lines <- unlist(lapply(terms, function(t) { w <- strwrap(t, WRAP); paste0(c("\001", rep("", length(w) - 1)), w) }))   # \001 marks a bulleted line
  h <- length(lines) * LH; top <- max(mean(b) - h / 2, last_bottom + 3); last_bottom <- top + h
  grid.lines(nu(c(XB - 2.2, XB, XB, XB - 2.2)), nu(c(b[1] + .5, b[1] + .5, b[2] - .5, b[2] - .5)), gp = gpar(col = "grey45", lwd = .45))
  grid.lines(nu(c(XB, XT - 1.2)), nu(c(mean(b), top + h / 2)), gp = gpar(col = "grey45", lwd = .45))
  for (k in seq_along(lines)) { yy <- top + (k - .5) * LH
    if (startsWith(lines[k], "\001")) grid.circle(nu(XT + .7), nu(yy), unit(.65, "native"), gp = gpar(fill = "black", col = NA))
    grid.text(sub("\001", "", lines[k], fixed = TRUE), nu(XT + 2.8), nu(yy), just = "left", gp = gpar(fontsize = 5.4)) } }
# circled cluster numbers on the violin slices (slots from fig5_annotated_placements.py), as in the published figure
slots <- plc$`_vio_slots`
if (!is.null(slots)) for (i in seq_len(nrow(slots))) {
  grid.circle(nu(440.2), nu(slots$top[i] + 4.2), unit(3.4, "native"), gp = gpar(fill = "white", col = "black", lwd = .5))
  grid.text(slots$cluster[i], nu(440.2), nu(slots$top[i] + 4.35), gp = gpar(fontsize = 5.2)) }
popViewport(); invisible(dev.off())
cat("overlay: genes of interest placed", nrow(g), "| not in this heatmap:", paste(missing, collapse = ","), "\n")
cat("GO: clusters with terms", paste(sort(unique(gt$slice)), collapse = ","), "| terms", nrow(gt), "\n")
