# bioRxiv v1 Figure 5 (revision Fig. 4): left annotation tracks (conserved %, SCR score, Cons&Ribo&MS, protein conservation, extension length, AIUPred disorder, screening)
# FAITHFUL COPY of M. Mariotti's code/combined_conservation_three_method_conf_validation_v38_thicker_medians_score_black.R (confirmed latest by M. Mariotti, 2026-12-02) (archive scr-fig4.tar.gz, md5 75bce444214cf65d53597d7fb4218409).
# Unchanged. Output reproduced M. Mariotti's v38 PDF with 0 differing pixels.
# Reads input/*, writes output/* relative to the working directory: run via workflow/figures/run_fig5_v1.sh.
# Published panel = this output + manual edits during figure assembly (headers, legends, colours; see docs/OPEN_QUESTIONS.md OQ60).
# Combined standalone aligned panel for Fig4:
# conserved strip + per-cluster % conserved bar, three_method_detection strip,
# confidence strip, validation V/X strip.
# Alignment matches Fig4 heatmap row order/splits: hclust ward.D2, row_split=8, row_gap=2mm.
# Source data tables are read-only; tj override is display-only in this plotting code.

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(grid)
  library(dplyr)
})

mat <- read.csv("input/matirx_for_heatmap_8_and_more_version2.tsv", sep = "", stringsAsFactors = FALSE)
row_anno <- read.csv("input/row_annotation_8_and_more_version2.tsv", sep = "", stringsAsFactors = FALSE)
three_methods_genes <- read.csv("input/3_methods_genes.csv")
seq_tbl <- read.delim("input/table_for_r_with_all_sequences_with_more_info.tsv", stringsAsFactors = FALSE)
aipred <- read.delim("input/AiUPred_summary.tsv", stringsAsFactors = FALSE)

# Recreate reporter-screen confidence_level from original code.
codon_rt_analysis_DGM <- read.delim("input/codon_rt_analysis_DGM.tsv")
info_lib <- read.delim("input/info_about_library.tsv")
codon_rt_analysis_DGM <- merge(
  codon_rt_analysis_DGM,
  info_lib[!duplicated(info_lib$structure_id), c("structure_id", "gene_ID", "location")],
  by = "structure_id",
  all.x = TRUE
)
medium_vs_low <- codon_rt_analysis_DGM[
  codon_rt_analysis_DGM$comp == "mediumVSlow2" & codon_rt_analysis_DGM$center == "median",
]
medium_vs_low <- medium_vs_low[rowSums(is.na(medium_vs_low)) != ncol(medium_vs_low),]

df_rep1 <- medium_vs_low %>%
  dplyr::filter(rep == 1) %>%
  dplyr::select(structure_id, gene_ID, log2mfc, fdr)
df_rep2 <- medium_vs_low %>%
  dplyr::filter(rep == 2) %>%
  dplyr::select(structure_id, gene_ID, log2mfc, fdr)
df_merged <- dplyr::inner_join(df_rep1, df_rep2, by = "structure_id", suffix = c("_rep1", "_rep2"))
df_merged_selected <- df_merged[
  (df_merged$log2mfc_rep1 > 0 & df_merged$fdr_rep1 < 0.1) &
    (df_merged$log2mfc_rep2 > 0 & df_merged$fdr_rep2 < 0.1),
]
df_best_per_gene <- df_merged %>%
  dplyr::mutate(
    confidence_level = dplyr::case_when(
      structure_id %in% df_merged_selected$structure_id ~ "2reps",
      ((fdr_rep1 < 0.1 & log2mfc_rep1 > 0) |
         (fdr_rep2 < 0.1 & log2mfc_rep2 > 0)) &
        !(structure_id %in% df_merged_selected$structure_id) ~ "1rep",
      TRUE ~ "0rep"
    ),
    confidence_rank = dplyr::case_when(
      confidence_level == "2reps" ~ 3,
      confidence_level == "1rep" ~ 2,
      confidence_level == "0rep" ~ 1
    )
  ) %>%
  dplyr::group_by(gene_ID_rep1) %>%
  dplyr::arrange(desc(confidence_rank), desc(log2mfc_rep1), desc(log2mfc_rep2), .by_group = TRUE) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()
df_best_per_gene$gene_ID <- df_best_per_gene$gene_ID_rep1

row_anno <- row_anno %>%
  dplyr::left_join(df_best_per_gene %>% dplyr::select(gene_ID, confidence_level), by = "gene_ID")

# SCR extension amino-acid composition from second_orf protein sequences.
# Classes: disorder=A,R,G,Q,E,K,P,S; order=N,C,I,L,F,V,W,Y; neutral=all other residues.
disorder_residues <- strsplit("ARGQEKPS", "")[[1]]
order_residues <- strsplit("NCILFVWY", "")[[1]]
calc_aa_counts <- function(protein_seq) {
  aa <- strsplit(gsub("[*[:space:]]", "", protein_seq), "")[[1]]
  data.frame(
    aa_disorder_n = sum(aa %in% disorder_residues),
    aa_order_n = sum(aa %in% order_residues),
    aa_neutral_n = sum(!(aa %in% c(disorder_residues, order_residues))),
    aa_total_n = length(aa)
  )
}
second_orf_seq <- seq_tbl %>%
  dplyr::filter(region == "second_orf") %>%
  dplyr::select(gene_ID, protein_seq)
aa_counts <- do.call(rbind, lapply(second_orf_seq$protein_seq, calc_aa_counts))
aa_counts <- cbind(second_orf_seq["gene_ID"], aa_counts)
row_anno <- row_anno %>% dplyr::left_join(aa_counts, by = "gene_ID")
row_anno$aa_disorder_n[is.na(row_anno$aa_disorder_n)] <- 0
row_anno$aa_order_n[is.na(row_anno$aa_order_n)] <- 0
row_anno$aa_neutral_n[is.na(row_anno$aa_neutral_n)] <- 0
row_anno$aa_total_n[is.na(row_anno$aa_total_n)] <- 0

# AiUPred disorder score for SCR extension; using mean_disorder from ORF_Type == "second".
colnames(aipred)[1] <- "gene_ID"
aipred_second <- aipred %>%
  dplyr::filter(ORF_Type == "second") %>%
  dplyr::select(gene_ID, mean_disorder, median_disorder, frac_disordered)
row_anno <- row_anno %>% dplyr::left_join(aipred_second, by = "gene_ID")
disorder_score <- row_anno$mean_disorder
disorder_score_min <- 0
disorder_score_max <- 1
disorder_score_col <- "#BDBDBD"
quant_bar_col <- "#BDBDBD"

confirmed_gene_ids <- c(
  "FBgn0000036", "FBgn0000179", "FBgn0005596", "FBgn0035914", "FBgn0036752",
  "FBgn0039536", "FBgn0032911", "FBgn0033712", "FBgn0000964"
)
not_confirmed_gene_ids <- c("FBgn0020637", "FBgn0029834", "FBgn0033667", "FBgn0051140")
row_anno$validation_luciferase <- dplyr::case_when(
  row_anno$gene_ID %in% confirmed_gene_ids ~ "confirmed SCR",
  row_anno$gene_ID %in% not_confirmed_gene_ids ~ "not confirmed SCR",
  TRUE ~ "not tested"
)
# MM-approved display-only override: tj/FBgn0000964 should be blank/not tested.
row_anno$validation_luciferase[row_anno$gene_ID == "FBgn0000964"] <- "not tested"

row_anno$three_method_detection <- dplyr::case_when(
  row_anno$gene_ID %in% three_methods_genes$gene_ID ~ "3 methods",
  TRUE ~ "NA"
)

conserved_flag <- row_anno$conserved == "conservation_SCR"
ext_len_raw <- row_anno$length_second_orf
ext_len_log10 <- log10(ext_len_raw + 0.01)
ext_len_min <- 1
ext_len_max <- max(ext_len_log10, na.rm = TRUE)
scr_score <- row_anno$final_score
scr_score_min <- 8
scr_score_max <- 15
tier_cols <- c("#5E3C99", "#B2ABD2", "#FDB863", "#E66101", "grey")
stop_colors <- c(TGA = "#1F77B4", TAA = "#58388F", TAG = "#FF7F0E", TAAA = "#BF2B0D", ATG_mut = "black", sense = "green")
stop_order <- c("TGA", "TAA", "TAG")
stop_codon <- row_anno$stop_codon
prot_cons <- row_anno$seq_identity_prot.second
prot_cons_min <- 0.25
prot_cons_max <- 1
three_flag <- row_anno$three_method_detection == "3 methods"
confidence_cols <- c("NA" = "white", "0rep" = "#D0D0D0", "1rep" = "#333333", "2reps" = "#0066FF")
confidence_key <- ifelse(is.na(row_anno$confidence_level), "NA", row_anno$confidence_level)
confidence_fill <- confidence_cols[confidence_key]
aa_comp_cols <- c(disorder = "#C76E3D", order = "#4B6F8C", neutral = "#D8D8D8")

# Recover exact ComplexHeatmap row slices/order.
hc_row <- hclust(dist(mat, method = "euclidean"), method = "ward.D2")
dummy <- matrix(seq_len(nrow(mat)), ncol = 1)
rownames(dummy) <- row_anno$gene_ID
ht <- Heatmap(
  dummy,
  cluster_rows = hc_row,
  cluster_columns = FALSE,
  row_split = as.integer(Sys.getenv("FIG5_K_GENES", "8")),
  row_gap = unit(2, "mm"),
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_heatmap_legend = FALSE,
  row_title = NULL,
  column_title = NULL
)
pdf(NULL)
ht_drawn <- draw(ht)
row_order_list <- row_order(ht_drawn)
dev.off()

slice_n <- vapply(row_order_list, length, integer(1))
slice_pct <- vapply(row_order_list, function(ix) mean(conserved_flag[ix], na.rm = TRUE) * 100, numeric(1))

# Color each per-cluster median line/text by that feature's median value:
# lowest cluster median = black; highest cluster median = dark red (#93251E).
median_ramp_col <- function(value, medians, low = "#000000", high = "#93251E") {
  finite_medians <- medians[is.finite(medians)]
  if (!is.finite(value) || length(finite_medians) == 0) return(low)
  mn <- min(finite_medians)
  mx <- max(finite_medians)
  if (!is.finite(mn) || !is.finite(mx) || mx <= mn) return(low)
  t <- pmax(0, pmin(1, (value - mn) / (mx - mn)))
  grDevices::rgb(grDevices::colorRamp(c(low, high))(t) / 255)
}
prot_cluster_medians <- vapply(row_order_list, function(ix) median(prot_cons[ix], na.rm = TRUE), numeric(1))
ext_cluster_medians <- vapply(row_order_list, function(ix) median(ext_len_log10[ix], na.rm = TRUE), numeric(1))
dis_cluster_medians <- vapply(row_order_list, function(ix) median(disorder_score[ix], na.rm = TRUE), numeric(1))
score_cluster_medians <- vapply(row_order_list, function(ix) median(scr_score[ix], na.rm = TRUE), numeric(1))

pdf("output/fig4_combined_left_annotations_v38_thicker_medians_score_black.pdf", width = 5.61, height = 10)
grid.newpage()

top_margin <- unit(0, "mm")
bottom_margin <- unit(0, "mm")
left_margin <- unit(6, "mm")
# Cluster gap scaled by Illustrator measurement: 4.24 -> 5.63, factor 1.327830.
row_gap <- unit(2.655660, "mm")
axis_h <- unit(0, "mm")
panel_h <- unit(1, "npc") - top_margin - bottom_margin - axis_h
row_unit_h <- (panel_h - row_gap * (length(slice_n) - 1)) / sum(slice_n)
bar_y0 <- bottom_margin + axis_h
bar_y_top <- bar_y0 + panel_h

strip_w <- unit(4.5, "mm")
small_gap <- unit(0.55, "mm")
bar_w <- unit(10.5, "mm")
post_bar_gap <- unit(0.8, "mm")
prot_bar_w <- unit(13.0, "mm")
prot_gap <- unit(0.8, "mm")
ext_bar_w <- unit(13.0, "mm")
aa_gene_bar_w <- unit(13.0, "mm")
score_bar_w <- unit(8.0, "mm")
ext_gap <- unit(1.0, "mm")
aa_gene_gap <- unit(1.0, "mm")
score_gap <- unit(1.0, "mm")

x_cons <- left_margin + strip_w / 2
bar_x0 <- x_cons + strip_w / 2 + small_gap
score_bar_x0 <- bar_x0 + bar_w + post_bar_gap
x_three <- score_bar_x0 + score_bar_w + score_gap + strip_w / 2
prot_bar_x0 <- x_three + strip_w / 2 + small_gap
ext_bar_x0 <- prot_bar_x0 + prot_bar_w + prot_gap
aa_gene_x0 <- ext_bar_x0 + ext_bar_w + ext_gap
x_conf <- aa_gene_x0 + aa_gene_bar_w + aa_gene_gap + strip_w / 2
x_val <- x_conf + strip_w + small_gap

grid_vals <- c(0, 25, 50, 75, 100)
# Compact text-only conserved percentage column.
grid.text("%", x = bar_x0 + unit(0.35, "mm"), y = bottom_margin - unit(0.8, "mm"),
          gp = gpar(fontsize = 15.6417, col = "darkgreen"), just = c("left", "bottom"))

# Protein conservation per-gene bar column axis/grid (0-1).
prot_breaks <- seq(prot_cons_min, prot_cons_max, by = 0.25)
# Extension-length per-gene bar column axis/grid (log10 nt), min displayed at 1.
ext_breaks <- seq(ext_len_min, ext_len_max, by = 1)
# AiUPred disorder score per-gene bar axis/grid (mean_disorder, 0-1).
disorder_breaks <- seq(0, 1, by = 0.25)
# SCR score per-gene bar column axis/grid, min=8 max=15.
score_breaks <- seq(scr_score_min, scr_score_max, by = 1)
# FIG5_LABEL_FIT=1: a median label that would leave its column is right-aligned at the column edge (layout only).
LABEL_FIT <- Sys.getenv("FIG5_LABEL_FIT") == "1"
median_label <- function(label, x_med, col_right, col) {
  gp <- gpar(col = col, fontsize = 12.9947, fontface = "bold")
  fits <- !LABEL_FIT || convertX(x_med + unit(0.7, "mm") + grobWidth(textGrob(label, gp = gp)), "mm", valueOnly = TRUE) <=
    convertX(col_right, "mm", valueOnly = TRUE) + 0.3
  grid.text(label, x = if (fits) x_med + unit(0.7, "mm") else col_right + unit(0.3, "mm"), y = y_bottom + h / 2,
            just = if (fits) "left" else "right", gp = gp)
}
symbol_df <- data.frame(x = numeric(), y = numeric(), label = character(), stringsAsFactors = FALSE)
gene_label_df <- data.frame(y = numeric(), label = character(), color = character(), stringsAsFactors = FALSE)
y_top <- bar_y_top
for (i in seq_along(row_order_list)) {
  ix <- row_order_list[[i]]
  h <- row_unit_h * length(ix)
  y_bottom <- y_top - h
  cell_h <- h / length(ix)

  # Continuous per-cluster backgrounds for bar tracks. This avoids row-by-row PDF seams.
  grid.rect(x = prot_bar_x0 + prot_bar_w / 2, y = y_bottom + h / 2,
            width = prot_bar_w, height = h,
            gp = gpar(fill = "#FAFAFA", col = NA))
  grid.rect(x = ext_bar_x0 + ext_bar_w / 2, y = y_bottom + h / 2,
            width = ext_bar_w, height = h,
            gp = gpar(fill = "#FCFCFC", col = NA))
  grid.rect(x = aa_gene_x0 + aa_gene_bar_w / 2, y = y_bottom + h / 2,
            width = aa_gene_bar_w, height = h,
            gp = gpar(fill = "#FCFCFC", col = NA))
  grid.rect(x = score_bar_x0 + score_bar_w / 2, y = y_bottom + h / 2,
            width = score_bar_w, height = h,
            gp = gpar(fill = "#FAFAFA", col = NA))

  for (j in seq_along(ix)) {
    idx <- ix[j]
    y_cell <- y_top - cell_h * (j - 0.5)
    grid.rect(x = x_cons, y = y_cell, width = strip_w, height = cell_h,
              gp = gpar(fill = if (conserved_flag[idx]) "darkgreen" else "white", col = NA))
    # Per-gene protein conservation bar, 0-1 scale. Slight vertical overlap avoids PDF hairline seams.
    prot_w <- prot_bar_w * pmax(0, pmin(1, (prot_cons[idx] - prot_cons_min) / (prot_cons_max - prot_cons_min)))
    grid.rect(x = prot_bar_x0 + prot_w / 2, y = y_cell, width = prot_w, height = cell_h * 1.12,
              gp = gpar(fill = quant_bar_col, col = quant_bar_col, lwd = 0))

    # Per-gene SCR extension length bar; log10 nt scale displayed from 1.
    gene_w <- ext_bar_w * pmax(0, pmin(1, (ext_len_log10[idx] - ext_len_min) / (ext_len_max - ext_len_min)))
    grid.rect(x = ext_bar_x0 + gene_w / 2, y = y_cell, width = gene_w, height = cell_h * 1.12,
              gp = gpar(fill = quant_bar_col, col = quant_bar_col, lwd = 0))

    # Per-gene AiUPred disorder score bar for SCR extension (mean_disorder, 0-1).
    dis_w <- aa_gene_bar_w * pmax(0, pmin(1, disorder_score[idx]))
    if (is.finite(dis_w)) {
      grid.rect(x = aa_gene_x0 + dis_w / 2, y = y_cell,
                width = dis_w, height = cell_h * 1.12,
                gp = gpar(fill = quant_bar_col, col = quant_bar_col, lwd = 0))
    }

    # Per-gene SCR score bar; displayed from 8 to 15.
    score_w <- score_bar_w * pmax(0, pmin(1, (scr_score[idx] - scr_score_min) / (scr_score_max - scr_score_min)))
    score_fill <- ifelse(scr_score[idx] >= 12, tier_cols[1], tier_cols[2])
    grid.rect(x = score_bar_x0 + score_w / 2, y = y_cell, width = score_w, height = cell_h * 1.12,
              gp = gpar(fill = score_fill, col = score_fill, lwd = 0))
    grid.rect(x = x_three, y = y_cell, width = strip_w, height = cell_h,
              gp = gpar(fill = if (three_flag[idx]) "black" else "white", col = NA))
    grid.rect(x = x_conf, y = y_cell, width = strip_w, height = cell_h,
              gp = gpar(fill = confidence_fill[idx], col = NA))
    grid.rect(x = x_val, y = y_cell, width = strip_w, height = cell_h,
              gp = gpar(fill = "white", col = NA))

    val <- row_anno$validation_luciferase[idx]
    if (identical(val, "confirmed SCR")) {
      symbol_df <- rbind(symbol_df, data.frame(x = as.numeric(convertX(x_val, "npc")), y = as.numeric(convertY(y_cell, "npc")), label = "V"))
    } else if (identical(val, "not confirmed SCR")) {
      symbol_df <- rbind(symbol_df, data.frame(x = as.numeric(convertX(x_val, "npc")), y = as.numeric(convertY(y_cell, "npc")), label = "X"))
    }

  }

  # Conserved percentage text only, left-justified in a compact column.
  pct <- slice_pct[i]
  grid.text(sprintf("%.0f%%", pct),
            x = bar_x0 + unit(0.35, "mm"), y = y_bottom + h / 2,
            just = "left",
            gp = gpar(fontsize = 13.9572, col = "darkgreen", fontface = "bold"))

  for (xb in prot_breaks) {
    xg <- prot_bar_x0 + prot_bar_w * ((xb - prot_cons_min) / (prot_cons_max - prot_cons_min))
    grid.lines(x = unit.c(xg, xg), y = unit.c(y_bottom, y_bottom + h),
               gp = gpar(col = adjustcolor("white", alpha.f = 0.45), lwd = 0.35))
  }
  prot_med <- median(prot_cons[ix], na.rm = TRUE)
  prot_med <- pmax(prot_cons_min, pmin(prot_cons_max, prot_med))
  x_prot_med <- prot_bar_x0 + prot_bar_w * ((prot_med - prot_cons_min) / (prot_cons_max - prot_cons_min))
  grid.lines(x = unit.c(x_prot_med, x_prot_med), y = unit.c(y_bottom, y_bottom + h),
             gp = gpar(col = median_ramp_col(prot_med, prot_cluster_medians), lwd = 1.8, lty = "11"))
  if (is.finite(prot_med)) {
    prot_med_col <- median_ramp_col(prot_med, prot_cluster_medians)
    median_label(sprintf("%.0f%%", 100 * prot_med), x_prot_med, prot_bar_x0 + prot_bar_w, prot_med_col)
  }

  # Redraw extension-length grid lines and per-cluster median over the bars.
  for (xb in ext_breaks) {
    xg <- ext_bar_x0 + ext_bar_w * ((xb - ext_len_min) / (ext_len_max - ext_len_min))
    grid.lines(x = unit.c(xg, xg), y = unit.c(y_bottom, y_bottom + h),
               gp = gpar(col = adjustcolor("white", alpha.f = 0.45), lwd = 0.35))
  }
  ext_med <- median(ext_len_log10[ix], na.rm = TRUE)
  ext_med <- pmax(ext_len_min, pmin(ext_len_max, ext_med))
  x_ext_med <- ext_bar_x0 + ext_bar_w * ((ext_med - ext_len_min) / (ext_len_max - ext_len_min))
  grid.lines(x = unit.c(x_ext_med, x_ext_med), y = unit.c(y_bottom, y_bottom + h),
             gp = gpar(col = median_ramp_col(ext_med, ext_cluster_medians), lwd = 1.8, lty = "11"))
  ext_med_raw <- median(ext_len_raw[ix], na.rm = TRUE)
  if (is.finite(ext_med_raw)) {
    ext_med_col <- median_ramp_col(ext_med, ext_cluster_medians)
    median_label(sprintf("%.0f", ext_med_raw), x_ext_med, ext_bar_x0 + ext_bar_w, ext_med_col)
  }
  # Redraw AiUPred disorder grid lines and per-cluster median over the bars.
  for (xb in disorder_breaks) {
    xg <- aa_gene_x0 + aa_gene_bar_w * xb
    grid.lines(x = unit.c(xg, xg), y = unit.c(y_bottom, y_bottom + h),
               gp = gpar(col = adjustcolor("white", alpha.f = 0.45), lwd = 0.35))
  }
  dis_med <- median(disorder_score[ix], na.rm = TRUE)
  if (is.finite(dis_med)) {
    x_dis_med <- aa_gene_x0 + aa_gene_bar_w * pmax(0, pmin(1, dis_med))
    grid.lines(x = unit.c(x_dis_med, x_dis_med), y = unit.c(y_bottom, y_bottom + h),
               gp = gpar(col = median_ramp_col(dis_med, dis_cluster_medians), lwd = 1.8, lty = "11"))
    dis_med_col <- median_ramp_col(dis_med, dis_cluster_medians)
    median_label(sprintf("%.0f%%", 100 * dis_med), x_dis_med, aa_gene_x0 + aa_gene_bar_w, dis_med_col)
  }

  # Redraw score grid lines and per-cluster median over the bars.
  for (xb in score_breaks) {
    xg <- score_bar_x0 + score_bar_w * ((xb - scr_score_min) / (scr_score_max - scr_score_min))
    grid.lines(x = unit.c(xg, xg), y = unit.c(y_bottom, y_bottom + h),
               gp = gpar(col = adjustcolor("white", alpha.f = 0.45), lwd = 0.35))
  }
  score_med <- median(scr_score[ix], na.rm = TRUE)
  score_med <- pmax(scr_score_min, pmin(scr_score_max, score_med))
  x_score_med <- score_bar_x0 + score_bar_w * ((score_med - scr_score_min) / (scr_score_max - scr_score_min))
  grid.lines(x = unit.c(x_score_med, x_score_med), y = unit.c(y_bottom, y_bottom + h),
             gp = gpar(col = "black", lwd = 1.8, lty = "11"))
  for (xcol in list(x_cons, x_three, x_conf, x_val)) {
    grid.rect(x = xcol, y = y_bottom + h / 2, width = strip_w, height = h,
              gp = gpar(fill = NA, col = "black", lwd = 0.18))
  }
  y_top <- y_bottom - row_gap
}

# Screening status per heatmap gene (read by fig5_annotation_overlay.R for the markers and label colours).
write.table(row_anno[, c("gene_ID", "symbol", "confidence_level", "validation_luciferase")],
            file = "output/fig5_screening_status.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Draw validation symbols last so nothing covers them.
if (nrow(symbol_df) > 0) {
  for (k in seq_len(nrow(symbol_df))) {
    grid.text(symbol_df$label[k], x = unit(symbol_df$x[k], "npc"), y = unit(symbol_df$y[k], "npc"),
              gp = gpar(fontsize = 7.4, col = "#0066FF", fontface = "bold", fontfamily = "Helvetica"))
  }
}

dev.off()

write.table(
  data.frame(slice = seq_along(slice_n), n_genes = slice_n, pct_conserved = slice_pct),
  file = "output/fig4_combined_left_annotations_v38_thicker_medians_score_black_cluster_pct.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)
