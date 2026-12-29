# Suppl. Fig. S48 (file name: old number S48). A = the Figure 5 heatmap with the SCR rate (same genes, row order, column tree and
# states); B = dot plot per gene cluster x sample type: dot size = % of ALL gene-library observations of the cluster in that sample
# type with SCR detected; colour = median SCR rate over the SCR-positive observations (grey if fewer than MIN_POS); no dot = never detected.
# SCR rate = extension FPKM / (canonical FPKM + 0.01). Drawn at print size (Arial, 6.5-8 pt); panel A keeps the published geometry.
# Usage: Rscript --vanilla s48_scr_rate_page.R <out_dir> <tag> <calls> <figure5_two_block_tables> <figure5_work>
suppressMessages({library(data.table); library(ComplexHeatmap); library(circlize); library(grid); library(ggplot2)})
a <- commandArgs(TRUE); stopifnot(length(a) == 5); out <- a[1]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
D <- a[3]; TB <- a[4]; COLA <- file.path(a[5], "input/col_annotation_8_and_more_version2.tsv")
rdm <- function(f) { S <- fread(file.path(D, f)); m <- as.matrix(S[, -1]); rownames(m) <- S[[1]]; m }
M <- rdm("matrix_state_lenGAM.tsv.gz"); ext <- rdm("matrix_extension_FPKM.tsv.gz"); can <- rdm("matrix_canonical_FPKM.tsv.gz")
cl <- fread(file.path(TB, "k2k6_gene_clusters.tsv")); sm <- fread(file.path(D, "sample_metadata.tsv")); gm <- fread(file.path(D, "gene_metadata.tsv"))
g <- cl$gene_ID; libs <- colnames(M); x <- M[g, ]; X <- x; X[x >= 4] <- 10L; k <- as.integer(sub("C", "", cl$cluster))
stopifnot(all(g %in% rownames(ext)), all(libs %in% colnames(ext)), identical(libs, sm$library))
rate <- ext[g, libs] / (can[g, libs] + 0.01); rate[is.na(rate)] <- 0
h <- x; h[] <- c(-3, -2, -1)[pmin(x, 3)]; h[x >= 4] <- pmin(pmax(rate[x >= 4], 0.001), 1)
hcc <- hclust(dist(t(X[cl$block == "broad", ])), "ward.D2"); grp <- cutree(hcc, 4); grp <- setNames(match(grp, unique(grp[hcc$order])), libs)
scr <- c("#FFD700", "#FFB700", "#FF4500", "#EB1515", "#7A0019")
col <- colorRamp2(c(-3, -2, -1, 0.001, 0.1, 0.25, 0.5, 1), c("white", "#C9C9C9", "#C6DCF5", scr))
cc <- c(ovaries = "#B34E9E", oocyte = "#F2A7CB", early_embryo = "#FFF0A8", mid_embryo = "#E09F3E", late_embryo = "#90A955", heads = "#2D6A4F", larvae = "#3A86FF", pupae = "#8EDCF5", bodies = "#B08968", S2_cells = "#8D8D8D")
nice <- function(z) gsub("_", " ", z); cats <- sm$category; nuc <- fread(COLA, fill = TRUE)
nc <- read.table(COLA, header = TRUE); nn <- if (all(libs %in% rownames(nc))) nc[libs, "nuclease"] else nc$nuclease[match(libs, nc[[1]])]; stopifnot(!anyNA(nn))
FT <- 8; FL <- 7; FK <- 6.5          # pt at print size: titles / labels / small labels
CAT <- c(oocyte = "Oocyte", ovaries = "Ovary", early_embryo = "Early embryo", mid_embryo = "Mid embryo", late_embryo = "Late embryo",
         larvae = "Larva", pupae = "Pupa", bodies = "Adult body", heads = "Adult head", S2_cells = "S2 cells")
stopifnot(all(cats %in% names(CAT)))
SA <- .75                            # common scale factor for the whole heatmap geometry (see header)
mmA <- function(v) unit(v * SA, "mm")
ht <- Heatmap(h, col = col, width = mmA(122.78), height = mmA(265.77), cluster_rows = FALSE, row_split = factor(k, 1:8), cluster_row_slices = FALSE, cluster_columns = as.dendrogram(hcc), column_split = 4,
  show_row_names = FALSE, show_column_names = FALSE, row_title = "%s", row_title_rot = 0, row_title_gp = gpar(fontsize = FT, fontface = "bold"), column_title = NULL,
  column_dend_height = mmA(10), column_dend_gp = gpar(lwd = .5),
  top_annotation = HeatmapAnnotation(category = cats, col = list(category = cc), show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = mmA(3.5)),
  bottom_annotation = HeatmapAnnotation(Nuclease = nn, col = list(Nuclease = c(MNase = "#EDEDED", RNAseI = "black", T1 = "#9E9E9E")), show_legend = FALSE,
    annotation_name_side = "left", annotation_name_gp = gpar(fontsize = FL), simple_anno_size = mmA(3.5)),
  left_annotation = rowAnnotation(`Conserved SCR` = ifelse(gm$conserved[match(g, gm$gene_ID)], "yes", "no"), col = list(`Conserved SCR` = c(yes = "darkgreen", no = "white")),
    show_legend = FALSE, annotation_name_rot = 90, annotation_name_side = "top", annotation_name_gp = gpar(fontsize = FL), simple_anno_size = mmA(5)),
  show_heatmap_legend = FALSE, row_gap = mmA(1.2), column_gap = mmA(1.2), use_raster = TRUE, raster_quality = 4)
# Legends: one compact block, same typography (titles FT bold, labels FL, keys 3 mm). Sample-type names as in B.
# The four heatmap states are those of Fig. 5 (not expressed, insufficient detection power, SCR not detected, SCR detected).
lg_cat <- Legend(labels = CAT[names(CAT) %in% cats], legend_gp = gpar(fill = cc[names(CAT)[names(CAT) %in% cats]]), title = "Sample type", ncol = 2, gap = unit(3, "mm"),
  labels_gp = gpar(fontsize = FL), title_gp = gpar(fontsize = FT, fontface = "bold"), grid_height = unit(3, "mm"), grid_width = unit(3, "mm"), border = "grey40")
lg_rate <- Legend(col_fun = colorRamp2(c(0.001, 0.1, 0.25, 0.5, 1), scr), at = c(0, 0.25, 0.5, 1), labels = c("0", "0.25", "0.5", "1"),
  title = "SCR rate", direction = "horizontal",
  legend_width = unit(38, "mm"), grid_height = unit(3, "mm"), labels_gp = gpar(fontsize = FL), title_gp = gpar(fontsize = FT, fontface = "bold"), title_position = "topleft")
lg_nuc <- Legend(labels = c("MNase", "RNase I"), legend_gp = gpar(fill = c("#EDEDED", "black")), border = "grey40", title = "Nuclease", nrow = 1,
  labels_gp = gpar(fontsize = FL), title_gp = gpar(fontsize = FT, fontface = "bold"), title_position = "topleft", grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
# Check and cross marks drawn as vector strokes (Arial has no \u2713/\u2717; a fallback font would be embedded and not editable in
# Illustrator, user report 2026-12-22); "not applicable" is an Arial en dash (text).
mark <- function(type, x, y, s = unit(1.1, "mm")) {
  if (type == "yes") grid.lines(unit.c(x - s, x - s * .25, x + s), unit.c(y, y - s * .8, y + s * .9), gp = gpar(lwd = .9, lineend = "round", linejoin = "round"))
  else if (type == "no") { grid.lines(unit.c(x - s * .8, x + s * .8), unit.c(y - s * .8, y + s * .8), gp = gpar(lwd = .9, lineend = "round"))
                           grid.lines(unit.c(x - s * .8, x + s * .8), unit.c(y + s * .8, y - s * .8), gp = gpar(lwd = .9, lineend = "round")) }
  else grid.text("\u2013", x, y, gp = gpar(fontsize = FL, col = "grey55")) }
state_table <- function(x, y) {           # top-left corner at (x, y); 40 x 27 mm
  hd <- c("Expressed", "Sufficient\ndetection power", "SCR\ndetected"); mk <- rbind(c("no", "na", "na"), c("yes", "no", "na"), c("yes", "yes", "no"), c("yes", "yes", "yes"))
  sw <- unit(4, "mm"); cw <- unit(c(10, 18, 10), "mm"); cx <- unit(c(5, 19, 33), "mm"); rh <- unit(4, "mm"); hh <- unit(7, "mm")
  grid.text("Gene in sample", x, y, just = c("left", "top"), gp = gpar(fontsize = FT, fontface = "bold"))
  y0 <- y - unit(4.5, "mm")
  for (j in 1:3) grid.text(hd[j], x + sw + cx[j], y0 - hh * .5, gp = gpar(fontsize = FK, lineheight = .9))
  fills <- c("white", "#C9C9C9", "#C6DCF5")
  for (r in 1:4) { yr <- y0 - hh - rh * (r - .5)
    if (r < 4) grid.rect(x + sw * .5, yr, unit(3, "mm"), unit(3, "mm"), gp = gpar(fill = fills[r], col = "grey40", lwd = .5)) else {
      for (q in 1:5) grid.rect(x + sw * .5 + unit(3, "mm") * ((q - .5) / 5 - .5), yr, unit(.6, "mm"), unit(3, "mm"), gp = gpar(fill = scr[q], col = NA))
      grid.rect(x + sw * .5, yr, unit(3, "mm"), unit(3, "mm"), gp = gpar(fill = NA, col = "grey40", lwd = .5)) }
    for (j in 1:3) mark(mk[r, j], x + sw + cx[j], yr) }
  grid.lines(unit.c(x, x + unit(40, "mm")), unit.c(y0 - hh, y0 - hh), gp = gpar(col = "grey40", lwd = .5))
}
# Key for the two non-coloured cases of B (grey dot vs no dot), drawn under B's size legend.
dot_key <- function(x, y) {
  grid.circle(x + unit(1.5, "mm"), y - unit(1.5, "mm"), unit(1.3, "mm"), gp = gpar(fill = "grey80", col = "grey45", lwd = .5))
  grid.text(sprintf("Grey dot: SCR detected in fewer than %d gene\u2013library\nobservations (median rate not shown)", MIN_POS),
            x + unit(4.5, "mm"), y - unit(.3, "mm"), just = c("left", "top"), gp = gpar(fontsize = FL, lineheight = .95))
  grid.text("No dot: SCR not detected", x + unit(4.5, "mm"), y - unit(7.5, "mm"), just = c("left", "top"), gp = gpar(fontsize = FL))
}
cells <- data.table(gene_ID = rep(g, length(libs)), sample = rep(libs, each = length(g)), state = as.vector(X), SCR_rate = as.vector(rate), gene_cluster = rep(k, length(libs)), sample_group = rep(letters[grp], each = length(g)))
fwrite(cells, file.path(out, "S48_cells.tsv.gz"), sep = "\t")
comp <- data.table(group = letters[grp], category = cats)[, .N, by = .(group, category)][order(group, -N)]; fwrite(comp, file.path(out, "S48_sample_groups.tsv"), sep = "\t")
MIN_POS <- 5L
ob <- data.table(gene_ID = rep(g, length(libs)), library = rep(libs, each = length(g)), category = rep(cats, each = length(g)),
                 cluster = rep(k, length(libs)), block = rep(cl$block, length(libs)), state = as.vector(x), SCR_rate = as.vector(rate))
dB <- ob[, .(n_libraries = uniqueN(library), n_genes = uniqueN(gene_ID), n_observations = .N, n_eligible = sum(state >= 3),
             n_positive = sum(state >= 4), n_genes_positive = uniqueN(gene_ID[state >= 4]),
             median_rate = if (any(state >= 4)) median(SCR_rate[state >= 4]) else NA_real_), by = .(cluster, block, category)]
stopifnot(all(dB$n_observations == dB$n_genes * dB$n_libraries), nrow(dB) == 80)
dB[, prevalence := 100 * n_positive / n_observations]; dB[, rate_shown := n_positive >= MIN_POS]
stopifnot(max(dB$prevalence) <= 75)
nlib <- sm[, .N, by = category]; LBL <- sub(" ", "\n", CAT)
xlab <- setNames(paste0(LBL[nlib$category], "\n(", nlib$N, ")"), nlib$category)[names(CAT)]
dB[, category := factor(category, names(CAT))]
fwrite(dB[order(cluster, category)], file.path(out, "S48B_dotplot_data.tsv"), sep = "\t")
dB[, yy := 9 - cluster]                                    # cluster 1 at the top, as in A
key <- data.table(category = factor(names(CAT), names(CAT)), yy = .25)   # sample-type colours of A under the dots
pB <- ggplot(dB[n_positive > 0], aes(category, yy)) +
  geom_point(data = key, shape = 22, size = 2.4, fill = cc[names(CAT)], colour = "grey40", stroke = .2) +
  geom_point(data = dB[n_positive > 0 & !rate_shown], aes(size = prevalence), shape = 21, fill = "grey80", colour = "grey45", stroke = .2) +
  geom_point(data = dB[rate_shown == TRUE], aes(size = prevalence, fill = median_rate), shape = 21, colour = "grey25", stroke = .2) +
  scale_size_area(name = "SCR prevalence (% of gene\u2013library observations)", max_size = 9, limits = c(0, 75), breaks = c(5, 10, 25, 50, 75)) +
  scale_fill_gradientn(colours = scr, values = c(0.001, .1, .25, .5, 1), limits = c(0, 1), oob = scales::squish, guide = "none") +
  scale_x_discrete(labels = xlab, drop = FALSE) + scale_y_continuous(breaks = 1:8, labels = 8:1, limits = c(-.15, 8.6), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + guides(size = guide_legend(nrow = 1, title.position = "top", override.aes = list(fill = "grey60", stroke = .2))) +
  theme_classic(base_size = FL, base_family = "Arial") +
  theme(axis.text.y = element_text(size = FT, face = "bold", colour = "black"), axis.text.x = element_text(size = FK, colour = "black", lineheight = .9),
        axis.line = element_line(linewidth = .2), axis.ticks = element_line(linewidth = .2), axis.ticks.length = unit(1, "mm"),
        panel.grid.major = element_line(colour = "grey92", linewidth = .15), legend.position = "bottom", legend.justification = "left",
        legend.title = element_text(size = FT, face = "bold"), legend.text = element_text(size = FL), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, -6), legend.key.spacing.x = unit(1.5, "mm"), plot.margin = margin(0, 2, 0, 0))
# ---- page (mm, print size; layout only). Plots are not rescaled: A keeps the geometry above, B its fixed 90 x 78.5 mm.
# Letters sit 1 mm above the top-left of each panel; outer margins cropped. Right column: B group on top (plot, size
# legend, grey/no-dot key); A's legends anchored to the bottom, beside the heatmap ("Gene in sample" nearest to it).
PAD <- unit(rep(.5, 4), "mm")
pdf(NULL); hd <- draw(ht, padding = PAD); HW <- convertWidth(ComplexHeatmap:::width(hd), "mm", TRUE); HH <- convertHeight(ComplexHeatmap:::height(hd), "mm", TRUE)
hR <- convertHeight(ComplexHeatmap:::height(lg_rate), "mm", TRUE); invisible(dev.off())
M <- 1; LET <- 4.5; WB <- 90; HB <- 78.5               # LET: room above A for its letter
XB <- M + HW + 3; W <- XB + WB + M; H <- M + HH + LET
vp <- function(x, y, w, h) viewport(unit(x, "mm"), unit(y, "mm"), unit(w, "mm"), unit(h, "mm"), just = c("left", "bottom"))
at <- function(o, x, y) draw(o, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "top"))
letter <- function(l, x, y) grid.text(l, unit(x, "mm"), unit(y + 1, "mm"), just = c("left", "bottom"), gp = gpar(fontsize = 10, fontface = "bold"))
pg <- function() { grid.newpage()
  pushViewport(vp(M, M, HW, HH)); draw(ht, newpage = FALSE, padding = PAD); upViewport()   # keep A's viewports for seekViewport
  seekViewport("matrix_1_dend_column_1"); yB <- convertY(deviceLoc(unit(0, "npc"), unit(1, "npc"))$y, "mm", TRUE); upViewport(0)   # top of A's dendrogram
  letter("A", M, M + HH - .5); letter("B", XB, yB)
  pushViewport(vp(XB, yB - HB, WB, HB)); print(pB, newpage = FALSE); popViewport()
  dot_key(unit(XB, "mm"), unit(yB - HB - 1.5, "mm"))
  yR <- M + 1 + 7 + hR                                   # bottom row: SCR rate (+ explanation) and nuclease
  at(lg_rate, XB, yR); at(lg_nuc, XB + 52, yR)
  grid.text("A: per gene and library\nB: median of SCR-positive observations", unit(XB, "mm"), unit(yR - hR - 1, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = FL, lineheight = .95))
  yT <- yR + 4 + 28                                      # top row: gene in sample (nearest the heatmap), sample type
  state_table(unit(XB, "mm"), unit(yT, "mm")); at(lg_cat, XB + 45, yT) }
cat(sprintf("heatmap drawn %.1f x %.1f mm; body %.1f x %.1f mm (SA = %.2f); page %.1f x %.1f mm\n", HW, HH, 122.78 * SA, 265.77 * SA, SA, W, H))
base <- file.path(out, paste0("S48_", a[2]))
cairo_pdf(paste0(base, ".pdf"), W / 25.4, H / 25.4, family = "Arial"); pg(); invisible(dev.off())
png(paste0(base, ".png"), W / 25.4, H / 25.4, "in", res = 400, type = "cairo", family = "Arial"); pg(); invisible(dev.off())
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(comp); print(cells[, .(pct = round(100 * mean(state == 10), 1)), by = .(gene_cluster, sample_group)] |> dcast(gene_cluster ~ sample_group))
