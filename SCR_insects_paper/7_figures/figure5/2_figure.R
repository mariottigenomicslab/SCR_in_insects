# Figure 5, step 2: the multi-panel figure (needs step 1). Copy of the working project's
# workflow/figures/fig5/fig5_two_block/2_figure.R (paths only).
# CG6282: published "o,x" kept in the v1 transcription, but V06 draws "o" only (validated, not in the dismissed list).
# Font: Arial, as in Figures 1-4. The figure is drawn at its printed size (6.7 in = 482 pt wide, journal full width); text 8 pt.
# The SCR+ vs SCR- expression tables (violin_*.tsv, TE_with_SCR.tsv) are still computed here because the boosting figure and
# other scripts read them, but the violin panel itself is not part of Figure 5.
# Expression tables: SCR+ and SCR- samples both need >= 3 expected reads; >= 3 samples per gene in each group; >= 12 genes per cluster.
# Usage (from SCR_insects_paper/; called by run_figure5.sh): Rscript --vanilla 7_figures/figure5/2_figure.R <calls> <out> <work> <fig5_inputs> <transcripts.tsv> <reference_TE.tsv>
suppressMessages({library(data.table); library(grid)})
set.seed(1)
MINS <- 3L
a <- commandArgs(TRUE); stopifnot(length(a) == 6); IN <- a[1]; OUT <- a[2]; W <- a[3]
TABOUT <- file.path(OUT, "tables"); FIGBASE <- file.path(OUT, "figures", "Figure5"); dir.create(dirname(FIGBASE), showWarnings = FALSE, recursive = TRUE)
GOI <- "7_figures/figure5/layout/genes_of_interest.tsv"
S <- fread(file.path(IN, "matrix_state_lenGAM.tsv.gz")); M <- as.matrix(S[, -1]); rownames(M) <- S$gene_ID
gm <- fread(file.path(IN, "gene_metadata.tsv")); sm <- fread(file.path(IN, "sample_metadata.tsv"))
gc_ <- fread(file.path(OUT, "tables", "k2k6_gene_clusters.tsv"))                     # rows in drawing order, top to bottom
libs <- colnames(M); cat_of <- sm$category; x <- M[gc_$gene_ID, ]; X <- x; X[x >= 4] <- 10L
gg <- gm[match(gc_$gene_ID, gene_ID)]; cl <- as.integer(sub("C", "", gc_$cluster)); N <- nrow(x); NK <- 8
ids <- list(restricted = intersect(rownames(M), gc_[block == "restricted", gene_ID]), broad = intersect(rownames(M), gc_[block == "broad", gene_ID]))
ids <- lapply(ids, function(i) gm$gene_ID[gm$gene_ID %in% i & gm$gene_ID %in% fread(file.path(IN, "genes_fig5.tsv"))$gene_ID])
ids <- lapply(ids, function(i) { z <- fread(file.path(IN, "genes_fig5.tsv"))$gene_ID; z[z %in% i] })
hcr <- lapply(ids, function(i) hclust(dist(X[i, ]), "ward.D2")); hcc <- hclust(dist(t(X[ids$broad, ])), "ward.D2")
stopifnot(identical(unlist(lapply(names(ids), function(b) ids[[b]][order.dendrogram(as.dendrogram(hcr[[b]]))])), gc_$gene_ID))
col_nuc <- read.table(file.path(W, "input/col_annotation_8_and_more_version2.tsv"), header = TRUE); nuc <- setNames(col_nuc$nuclease, rownames(col_nuc))
if (!all(libs %in% names(nuc))) nuc <- setNames(col_nuc$nuclease, col_nuc[[1]]); stopifnot(all(libs %in% names(nuc)))

# ---- track data ----
T3 <- fread(file.path(W, "ref/three_models_joint_Jungreis_with_col_names_version6_with_reb.tsv"), select = c("gene_ID", "symbol", "length_second_orf", "seq_identity_prot.second"))
T3 <- T3[match(gc_$gene_ID, gene_ID)]
ai <- fread(file.path(W, "input/AiUPred_summary.tsv")); setnames(ai, 1, "gene_ID"); dis <- ai[ORF_Type == "second"][match(gc_$gene_ID, gene_ID), mean_disorder]
three <- gc_$gene_ID %in% fread(file.path(W, "input/3_methods_genes.csv"))$gene_ID
cd <- fread(file.path(W, "input/codon_rt_analysis_DGM.tsv")); info <- fread(file.path(W, "input/info_about_library.tsv"))
cd <- merge(cd[comp == "mediumVSlow2" & center == "median"], unique(info[, .(structure_id, gene_ID)], by = "structure_id"), by = "structure_id", all.x = TRUE)
mm <- merge(cd[rep == 1, .(structure_id, gene_ID, l1 = log2mfc, f1 = fdr)], cd[rep == 2, .(structure_id, l2 = log2mfc, f2 = fdr)], by = "structure_id")
h1 <- mm$l1 > 0 & mm$f1 < .1; h2 <- mm$l2 > 0 & mm$f2 < .1; mm[, conf := fifelse(h1 %in% TRUE & h2 %in% TRUE, 3L, fifelse(h1 %in% TRUE | h2 %in% TRUE, 2L, 1L))]
scr_st <- mm[order(-conf, -l1, -l2), .(conf = conf[1]), by = gene_ID][match(gc_$gene_ID, gene_ID), conf]
dismissed <- gc_$gene_ID %in% c("FBgn0020637", "FBgn0029834", "FBgn0033667", "FBgn0051140")
len <- T3$length_second_orf; prot <- T3[["seq_identity_prot.second"]]; score <- gg$final_score

# ---- violin data: existing table script, with the new states and clusters; both groups are restricted to samples with >= 3 expected reads (same eligibility for SCR+ and SCR-) ----
EX <- fread(file.path(IN, "matrix_expected_reads.tsv.gz")); ex <- as.matrix(EX[, -1]); rownames(ex) <- EX$gene_ID; ok <- ex[rownames(x), libs] >= 3; ok[is.na(ok)] <- FALSE
tm <- x; tm[x >= 4] <- 10L; tm[x == 3] <- 2L; tm[x <= 2] <- 1L; tm[!ok] <- 1L; rownames(tm) <- paste0(gg$transcript_id, "_second_orf")
write.table(as.data.frame(tm), file.path(TABOUT, "violin_input_matrix.tsv"), sep = " ", quote = FALSE)
fwrite(data.table(gene_ID = gc_$gene_ID, all_clusters_table = cl), file.path(TABOUT, "violin_input_clusters.tsv"), sep = "\t")
Sys.setenv(FIG5_TE_NORM = "separate", FIG5_TIER_BOUNDARIES = "12,9,6")   # V06 tiers; the default 12,8,4 is v1 and labelled mIF3 (score 8) tier 2   # DECISIONS S28: TMM within Ribo-seq and within RNA-seq
st <- system2("Rscript", c("--vanilla", "7_figures/figure5/fig5_te_table.R", file.path(W, "ref/counts_ribo_corrected_rna_featurecounts.tsv"),
  file.path(a[4], "in/metadata_table_percentage_mapped_reads.tsv"), a[5],
  file.path(TABOUT, "violin_input_matrix.tsv"), file.path(TABOUT, "violin_input_clusters.tsv"), file.path(W, "ref/three_models_joint_Jungreis_with_col_names_version5.tsv"),
  file.path(TABOUT, "TE_with_SCR.tsv"), a[6]), stdout = file.path(OUT, "te.log"), stderr = file.path(OUT, "te.log"))
stopifnot(st == 0)
te <- fread(file.path(TABOUT, "TE_with_SCR.tsv"))[SCR_group %in% c("SCR", "nSCR") & orf == "main_orf"]
ge <- te[, .(ribo = mean(log2(ribo_expr + .1)), rna = mean(log2(rna_expr + .1)), n = .N), by = .(gene_ID, transcript_id, cluster = all_clusters_table, SCR_group)]
ge <- dcast(ge, gene_ID + transcript_id + cluster ~ SCR_group, value.var = c("ribo", "rna", "n"))
ab <- ge[pmin(n_SCR, n_nSCR) >= MINS][, .(gene_ID, cluster, Ribo = ribo_SCR - ribo_nSCR, RNA = rna_SCR - rna_nSCR)][!is.na(Ribo) & !is.na(RNA)]
keep <- ab[, .N, by = cluster][N >= 12, cluster]
pd <- melt(ab[cluster %in% keep], id.vars = c("gene_ID", "cluster"), variable.name = "metric", value.name = "logFC")
pd <- pd[, .SD[logFC >= quantile(logFC, .05) & logFC <= quantile(logFC, .95)], by = .(metric, cluster)]
stats <- dcast(pd, gene_ID + cluster ~ metric, value.var = "logFC")[!is.na(Ribo) & !is.na(RNA), .(p = wilcox.test(Ribo, RNA, paired = TRUE, alternative = "greater")$p.value, genes_paired = .N), by = cluster]
stats[, p_adj := p.adjust(p, "BH")][, sig := fifelse(p_adj < .001, "***", fifelse(p_adj < .01, "**", fifelse(p_adj < .05, "*", "ns")))]
med <- pd[, .(pct = (2^median(logFC) - 1) * 100), by = .(cluster, metric)]
fwrite(pd, file.path(TABOUT, "violin_plotted.tsv"), sep = "\t")
fwrite(merge(merge(ab[, .(genes_qualifying = .N), by = cluster], dcast(med, cluster ~ metric, value.var = "pct"), all.x = TRUE), stats, all.x = TRUE), file.path(TABOUT, "violin_summary.tsv"), sep = "\t")
go <- fread(file.path(OUT, "tables", "k2k6_GO_shown.tsv"))
fwrite(data.table(gc_, final_score = score, conserved = gg$conserved, three_methods = three, protein_conservation = prot, extension_nt = len, mean_disorder = dis, screening = scr_st, validated = gg$validated),
  file.path(TABOUT, "figure5_track_data.tsv"), sep = "\t")

# ---- layout (inches at printed size, origin bottom left; all text 8 pt) ----
FS <- 8; WD <- 6.7; HT <- 8.75; u <- function(v) unit(v, "in")
rect <- function(x0, y0, w, h, fill, col = NA, lwd = .5) grid.rect(u(x0), u(y0), u(w), u(h), just = c("left", "bottom"), gp = gpar(fill = fill, col = col, lwd = lwd))
txt <- function(s, x0, y0, size = FS, face = "plain", col = "black", just = "centre", rot = 0) grid.text(s, u(x0), u(y0), just = just, rot = rot, gp = gpar(fontsize = size, fontface = face, col = col, lineheight = .95))
ln <- function(xx, yy, col = "black", lwd = .5, lty = 1) grid.lines(u(xx), u(yy), gp = gpar(col = col, lwd = lwd, lty = lty))
YTOP <- 6.55; YBOT <- .42; GC <- .03; GB <- .1; RH <- (YTOP - YBOT - (NK - 2) * GC - GB) / N; LH <- FS * 1.15 / 72   # line height (in)
y_top <- numeric(N); y <- YTOP; for (i in seq_len(N)) { if (i > 1 && cl[i] != cl[i - 1]) y <- y - if (gc_$block[i] != gc_$block[i - 1]) GB else GC; y_top[i] <- y; y <- y - RH }
yc <- y_top - RH / 2; K1 <- sapply(1:NK, function(k) max(y_top[cl == k])); K0 <- sapply(1:NK, function(k) min(y_top[cl == k]) - RH); KC <- (K0 + K1) / 2
co <- hcc$order; grp <- cutree(hcc, 4)[co]; HX <- .84; CW <- .027; CG <- .035
xl <- HX + (seq_along(co) - 1) * CW + c(0, cumsum(diff(grp) != 0)) * CG; xc <- xl + CW / 2; HXR <- max(xl) + CW
tx <- HXR + .05; TW <- .27
trk <- list(cons = c(tx, .09), score = c(tx + .42, .26), three = c(tx + .72, .07), prot = c(tx + .83, TW), len = c(tx + .83 + TW + .04, TW), dis = c(tx + .83 + 2 * (TW + .04), TW), scr = c(tx + .83 + 3 * (TW + .04) + .02, .09))
GOI_X <- trk$scr[1] + trk$scr[2] + .03; GO_X <- GOI_X + .06; GO_W <- WD - GO_X - .03   # GO terms: box in the free space right of clusters 3-5
COL <- c(`1` = "white", `2` = "#C9C9C9", `3` = "#86C1F6", `10` = "black")
cats <- c(early_embryo = "early embryo", mid_embryo = "mid embryo", late_embryo = "late embryo", oocyte = "oocyte", pupae = "pupae", larvae = "larvae", S2_cells = "S2 cells", heads = "heads", bodies = "bodies", ovaries = "ovaries")
CC <- c(early_embryo = "#FFF0A8", mid_embryo = "#E09F3E", late_embryo = "#90A955", oocyte = "#F2A7CB", pupae = "#8EDCF5", larvae = "#3A86FF", S2_cells = "#8D8D8D", heads = "#2D6A4F", bodies = "#B08968", ovaries = "#B34E9E")
NC <- c(MNase = "#EDEDED", RNAseI = "black", T1 = "#9E9E9E")
ramp <- function(v, all) { r <- range(all, na.rm = TRUE); rgb(colorRamp(c("#000000", "#93251E"))(if (diff(r) > 0) (v - r[1]) / diff(r) else 0), maxColorValue = 255) }
spread <- function(want, gap, lo, hi) { o <- order(-want); p <- want[o]; for (i in seq_along(p)[-1]) p[i] <- min(p[i], p[i - 1] - gap); if (p[length(p)] < lo) { p[length(p)] <- lo; for (i in rev(seq_along(p))[-1]) p[i] <- max(p[i], p[i + 1] + gap) }; p <- pmin(p, hi); r <- numeric(length(want)); r[o] <- p; r }
sw <- function(s, face = "plain") convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = FS, fontface = face))), "in", TRUE)
wrapw <- function(s, w) { wd <- strsplit(s, " ")[[1]]; out <- character(); cur <- ""; for (z in wd) { t <- if (cur == "") z else paste(cur, z); if (cur != "" && sw(t) > w) { out <- c(out, cur); cur <- z } else cur <- t }; c(out, cur) }

draw_fig <- function() {
  grid.newpage()
  # dendrograms (genes: root at x = .37, leaves at .62; samples: above the category bar)
  dend <- function(hc, pos, h2c) { m <- hc$merge; nx <- nh <- numeric(nrow(m)); for (i in seq_len(nrow(m))) { p <- sapply(m[i, ], function(j) if (j < 0) c(pos[-j], 0) else c(nx[j], nh[j])); h <- hc$height[i]; h2c(p[1, ], p[2, ], h); nx[i] <- mean(p[1, ]); nh[i] <- h } }
  for (b in names(ids)) { i <- ids[[b]]; pos <- yc[match(i, gc_$gene_ID)]; mx <- max(hcr[[b]]$height); fx <- function(h) .62 - sqrt(h / mx) * .25
    dend(hcr[[b]], pos, function(p, hh, h) ln(c(fx(hh[1]), fx(h), fx(h), fx(hh[2])), c(p[1], p[1], p[2], p[2]), lwd = .25)) }
  posx <- numeric(67); posx[co] <- xc; mx <- max(hcc$height); fy <- function(h) YTOP + .14 + sqrt(h / mx) * .6
  dend(hcc, posx, function(p, hh, h) ln(c(p[1], p[1], p[2], p[2]), c(fy(hh[1]), fy(h), fy(h), fy(hh[2])), lwd = .3))
  txt("Genes", .07, (YTOP + YBOT) / 2, FS, "bold", rot = 90)
  for (k in 1:NK) { rect(.645, K0[k], .14, K1[k] - K0[k], "#D6D6D6"); grid.circle(u(.715), u(KC[k]), u(.062), gp = gpar(fill = "white", col = "black", lwd = .5)); txt(k, .715, KC[k], FS) }
  for (b in names(ids)) { r <- range(y_top[gc_$block == b]); txt(sprintf("%s\ntranslation (%d)", c(restricted = "Restricted", broad = "Broad")[b], length(ids[[b]])), .235, (r[1] - RH + r[2]) / 2, FS, "bold", rot = 90) }
  # heatmap, column bars
  for (j in seq_along(co)) { l <- co[j]; for (v in names(COL)[-1]) { i <- which(X[, l] == as.integer(v)); if (length(i)) grid.rect(u(rep(xl[j], length(i))), u(y_top[i]), u(CW + .001), u(RH + .001), just = c("left", "top"), gp = gpar(fill = COL[v], col = NA)) }
    rect(xl[j], YTOP + .03, CW, .09, CC[cat_of[l]]); rect(xl[j], YBOT - .1, CW, .07, NC[nuc[libs[l]]]) }
  for (g in unique(grp)) for (k in 1:NK) { j <- which(grp == g); rect(min(xl[j]), K0[k], max(xl[j]) + CW - min(xl[j]), K1[k] - K0[k], NA, "grey70", .3) }
  # tracks
  bar <- function(t, v, lo, hi, fill) { f <- pmin(pmax((v - lo) / (hi - lo), 0), 1); ok <- which(!is.na(f) & f > 0); grid.rect(u(rep(t[1], length(ok))), u(y_top[ok]), u(f[ok] * t[2]), u(RH * .92), just = c("left", "top"), gp = gpar(fill = if (length(fill) > 1) fill[ok] else fill, col = NA)) }
  for (t in trk) for (k in 1:NK) rect(t[1], K0[k], t[2], K1[k] - K0[k], "#FBFBFB", "grey75", .25)
  i <- which(gg$conserved); grid.rect(u(rep(trk$cons[1], length(i))), u(y_top[i]), u(trk$cons[2]), u(RH), just = c("left", "top"), gp = gpar(fill = "darkgreen", col = NA))
  i <- which(three); grid.rect(u(rep(trk$three[1], length(i))), u(y_top[i]), u(trk$three[2]), u(RH), just = c("left", "top"), gp = gpar(fill = "#93251E", col = NA))   # same dark red as the header (user 2026-12-17; v1 was black)
  sc <- c("#D0D0D0", "#333333", "#0066FF"); i <- which(!is.na(scr_st)); grid.rect(u(rep(trk$scr[1], length(i))), u(y_top[i]), u(trk$scr[2]), u(RH), just = c("left", "top"), gp = gpar(fill = sc[scr_st[i]], col = NA))
  llen <- log10(len + .01); lmax <- max(llen, na.rm = TRUE)
  bar(trk$score, score, 8, 15, ifelse(score >= 12, "#5E3C99", "#B2ABD2"));   # v1 style: dark purple = tier 1 (>= 12), light = tier 2
  bar(trk$prot, prot, .25, 1, "#BDBDBD"); bar(trk$len, llen, 1, lmax, "#BDBDBD"); bar(trk$dis, dis, 0, 1, "#BDBDBD")
  summ <- function(t, v, lo, hi, lab, show = TRUE, vv = v) { m <- sapply(1:NK, function(k) median(v[cl == k], na.rm = TRUE)); for (k in 1:NK) { xx <- t[1] + min(max((m[k] - lo) / (hi - lo), 0), 1) * t[2]; col <- ramp(m[k], m); ln(c(xx, xx), c(K0[k], K1[k]), col, 1.1, "11")
      if (show) { s <- lab(median(vv[cl == k], na.rm = TRUE)); grid.rect(u(t[1] + t[2] / 2), u(KC[k]), u(sw(s, "bold") + .02), u(LH * .85), gp = gpar(fill = adjustcolor("white", .75), col = NA)); txt(s, t[1] + t[2] / 2, KC[k], FS, "bold", col) } } }
  summ(trk$score, score, 8, 15, function(z) z, FALSE); summ(trk$prot, prot, .25, 1, function(z) sprintf("%.0f%%", 100 * z)); summ(trk$len, llen, 1, lmax, function(z) sprintf("%.0f", z), vv = len); summ(trk$dis, dis, 0, 1, function(z) sub("^0", "", sprintf("%.2f", z)))   # AIUPred score 0-1, published style ".70" (not %)
  for (k in 1:NK) txt(sprintf("%.0f%%", 100 * mean(gg$conserved[cl == k])), trk$cons[1] + trk$cons[2] + .025, KC[k], FS, "bold", "darkgreen", just = "left")
  heads <- list(cons = "conserved SCR", score = "SCR score", three = "Cons & Ribo & MS", prot = "Protein extension\nconservation", len = "Extension length\n(nt, log10 scale)", dis = "Median disorder\nscore (AIUPred)", scr = "Screening")
  hc_ <- c(cons = "darkgreen", score = "#5E3C99", three = "#93251E"); for (n in names(heads)) { t <- trk[[n]]; cc <- if (n %in% names(hc_)) hc_[n] else "black"; txt(heads[[n]], t[1] + t[2] / 2, YTOP + .1, FS, col = cc, just = "left", rot = 90); ln(c(t[1], t[1] + t[2]), rep(YTOP + .05, 2), cc, .9) }
  # screening validation marks and genes of interest
  gi <- as.data.table(read.delim(GOI, comment.char = "#")); gi[symbol == "CG6282", markers := "o"]; extra <- setdiff(gg$symbol[gg$validated], gi$symbol); gi <- rbind(gi, data.table(symbol = extra, colour = rep("blue", length(extra)), markers = rep("o", length(extra))), fill = TRUE)
  gi[, row := match(symbol, gg$symbol)]; gi <- gi[!is.na(row)][order(row)]; ly <- spread(yc[gi$row], LH, YBOT, YTOP - LH / 2)
  for (i in which(dismissed)) txt("x", trk$scr[1] + trk$scr[2] + .035, yc[i], FS, col = "#0066FF")
  for (j in seq_len(nrow(gi))) { col <- if (gi$colour[j] == "blue") "#0066CC" else "black"; x0 <- GOI_X + .05; ln(c(x0, x0 + .06, x0 + .11), c(yc[gi$row[j]], ly[j], ly[j]), col, .4)
    txt(paste(if (!is.na(gi$markers[j]) && gi$markers[j] != "") paste(gsub(",", " ", gi$markers[j]), "") else "", gi$symbol[j], sep = ""), x0 + .13, ly[j], FS, col = col, just = "left") }
  txt("Genes of\ninterest", GOI_X + .55, YTOP + .1, FS, just = c("centre", "bottom")); ln(c(GOI_X + .05, WD - .05), rep(YTOP + .05, 2), lwd = .9)
  # GO terms: the three most significant terms per cluster with significant enrichment, listed in the free space right of clusters 3-5
  GL <- LH * .95; gtop <- K0[2] - .2; y <- gtop - LH
  txt("GO enrichment (biological process)", GO_X, gtop, FS, "bold", just = "left"); ln(c(GO_X, WD - .05), rep(gtop - LH * .55, 2), lwd = .6)
  for (k in 1:NK) { t <- go[cluster == paste0("C", k), Description]; if (!length(t)) next; y <- y - GL * .4
    grid.circle(u(GO_X + .065), u(y), u(.062), gp = gpar(fill = "white", col = "black", lwd = .5)); txt(k, GO_X + .065, y, FS)
    for (z in t) { w <- wrapw(z, GO_W - .27); txt("\u2022", GO_X + .17, y, FS); for (l in w) { txt(l, GO_X + .24, y, FS, just = "left"); y <- y - GL } } }
  below <- max(c(K1[6], ly[gi$row %in% which(cl >= 6)] + LH / 2)); if (y + GL / 2 < below) warning("GO box overlaps the gene labels below it")
  # legends (top row)
  box <- function(x0, y0, w, h) grid.roundrect(u(x0), u(y0), u(w), u(h), just = c("left", "bottom"), r = u(.05), gp = gpar(fill = NA, col = "black", lwd = .6))
  LT <- HT - .04; LB <- HT - 1.02; box(.03, LB, 1.84, LT - LB); txt("Heatmap", .1, LT - .1, FS, "bold", just = "left"); lab <- c("not expressed", "insufficient sampling", "expressed, SCR not detected", "SCR detected")
  for (j in 1:4) { yy <- LT - .1 - j * LH * 1.2; rect(.1, yy - .05, .18, .1, COL[j], "grey40"); txt(lab[j], .33, yy, FS, just = "left") }
  sx0 <- 1.94; box(sx0, LB, 2.5, LT - LB); txt("Sample category", sx0 + .07, LT - .1, FS, "bold", just = "left"); cxw <- c(0, 1.0, 1.75)
  for (j in seq_along(cats)) { cx <- sx0 + .07 + cxw[(j - 1) %/% 4 + 1]; cy <- LT - .1 - (((j - 1) %% 4) + 1) * LH * 1.2; rect(cx, cy - .05, .14, .1, CC[names(cats)[j]]); txt(cats[j], cx + .18, cy, FS, just = "left") }
  sx <- 4.51; box(sx, LB, WD - sx - .03, LT - LB); txt("Screening", sx + .07, LT - .1, FS, "bold", just = "left")
  for (j in 1:3) { yy <- LT - .1 - j * LH * 1.2; rect(sx + .07, yy - .05, .18, .1, sc[j], "grey40"); txt(c("not significant", "significant 1 replicate", "significant 2 replicates")[j], sx + .3, yy, FS, just = "left") }
  txt("white = untested", sx + .07, LT - .1 - 4 * LH * 1.2, FS, just = "left"); txt("o = validated;  x = dismissed", sx + .07, LT - .1 - 5 * LH * 1.2, FS, just = "left")
  # nuclease legend (bottom)
  txt("Nuclease", HX, YBOT - .23, FS, "bold", just = "left"); nn <- intersect(c("MNase", "RNAseI", "T1"), nuc); for (j in seq_along(nn)) { xx <- HX + .62 + (j - 1) * .75; rect(xx, YBOT - .28, .14, .1, NC[nn[j]], "grey40"); txt(c(MNase = "MNase", RNAseI = "RNase I", T1 = "T1")[nn[j]], xx + .19, YBOT - .23, FS, just = "left") }
}
cairo_pdf(paste0(FIGBASE, ".pdf"), WD, HT, family = "Arial"); draw_fig(); invisible(dev.off())
png(paste0(FIGBASE, ".png"), WD, HT, "in", res = 300, type = "cairo", family = "Arial"); draw_fig(); invisible(dev.off())
print(fread(file.path(TABOUT, "violin_summary.tsv"))); cat("genes of interest not shown:", setdiff(as.data.table(read.delim(GOI, comment.char = "#"))$symbol, gg$symbol), "\nmissing disorder:", sum(is.na(dis)), "| nuclease:", unique(nuc), "\n")
