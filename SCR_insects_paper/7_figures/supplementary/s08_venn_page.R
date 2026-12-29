#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S4 (manuscript layout): Venn diagrams.
# Category: figure regeneration for any analysis version (faithful port; overlaps and Fisher tests recomputed).
#
# Port of final_paper_figures.Rmd l.230-505 (caption media-1.pdf p.4).
#   A  GBM / LR / NNET calls within the POSITIVE training set (conserved SCR), in-sample predictions
#   B  the same within the NEGATIVE training set (ultrastop pseudo-extensions)
#      (the published counts equal the in-sample training predictions, c05_ml/predictions.tsv role training_in_sample:
#       v1 positives 364 - 30 called by no model = 334 = sum of panel A; the notebook block that reads them from T3
#       gives 336, so the published panel was made from the training predictions)
#   C  current study (all tiers = T3) vs Jungreis et al. 2016 (column Transcript.ID) vs Dunn et al. (Transcript.ID.Dunn2013),
#      data/inputs/c21_counts/three_sourses_annotation_3UTR_extension.csv
#   D  the same with tiers 1-2 only (tiers of the run: 12/8/4, or tier_group when the T3 carries score_max)
#   Fisher's exact test (one-sided, greater) on the gene background CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016
#   (unique gene IDs), as in the notebook; values for the caption go to S08_numbers.tsv.
#   ggvenn(white fills, stroke 0.6, text 5); set titles and panel letters were page edits, drawn here in R.
# Usage: [S08_UNIVERSE=all|catalogue] Rscript --vanilla workflow/figures/suppl/s08_venn_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S08_<tag>.pdf/.png, S08_numbers.tsv, S08_sessionInfo.txt
# =============================================================================
# Text >= 8 pt at print size (user requirement 2026-12-03): print width 5.5 in, canvas 10 in -> minimum 14.5 pt on the canvas.
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(ggvenn); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S08_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
nums <- list(); note <- function(panel, item, value) nums[[length(nums) + 1]] <<- data.frame(panel, item, value = as.character(value))

pr <- read.delim(file.path(run, "c05_ml/predictions.tsv"), stringsAsFactors = FALSE)
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
ann <- read.delim(file.path(WP, "data/inputs/c21_counts/three_sourses_annotation_3UTR_extension.csv"), stringsAsFactors = FALSE)
jung <- unique(as.character(ann$Gene.ID[!is.na(ann$Transcript.ID) & ann$Transcript.ID != ""]))
dunn <- unique(as.character(ann$Gene.ID[!is.na(ann$Transcript.ID.Dunn2013) & ann$Transcript.ID.Dunn2013 != ""]))
bg <- unique(read.delim(file.path(WP, "data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv"),
                        header = FALSE, stringsAsFactors = FALSE)$V2)
# Gene universe for the Fisher tests of panels C-D (env S08_UNIVERSE; default "all" = published behaviour).
# "catalogue" (user decisions 2026-12-16): the Venn diagrams keep the FULL published lists (exact Jungreis-Dunn overlap, as in
# Dunn et al.); only the Fisher tests are done within the genes that could enter the catalogue, i.e. genes of the ML matrix that pass the
# catalogue rule of DECISIONS S21 (mean canonical-CDS Ribo-Seq density >= 1e-3; conserved SCR genes exempt, conserved =
# the pipeline label Jungreis_detected_Ribo_detected == YES of the ML matrix). C-D deliberately draw the PUBLISHED lists
# (Jungreis 2016: 327 genes; Dunn), since they compare papers; the pipeline conserved set was updated later (user 2026-12-16). The Jungreis and
# Dunn lists are intersected with it inside fisher_ov() only, and the Fisher background is the universe; the current-study sets lie inside it.
UNIV <- Sys.getenv("S08_UNIVERSE", "all"); stopifnot(UNIV %in% c("all", "catalogue"))
if (UNIV == "catalogue") {
  # release: step 3 saves the ML matrix as ml_matrix.rds (rownames = gene_ID; same genes and values as the working ml_matrix.tsv)
  mlm <- readRDS(file.path(run, "c05_ml/ml_matrix.rds")); mlm <- data.frame(gene_ID = rownames(mlm), mean_coverage_main = as.numeric(mlm[, "mean_coverage_main"]),
                                                                            Jungreis_detected_Ribo_detected = as.character(mlm[, "Jungreis_detected_Ribo_detected"]), stringsAsFactors = FALSE)
  U <- unique(as.character(mlm$gene_ID[mlm$mean_coverage_main >= 1e-3 | mlm$Jungreis_detected_Ribo_detected == "YES"]))
  note("C-D", "universe", "catalogue-eligible genes (ML matrix, CDS density >= 1e-3 or conserved SCR label)")
  note("C-D", "universe genes", length(U))
  note("C-D", "Jungreis 2016 genes drawn / in Fisher test", paste(length(jung), length(intersect(jung, U)), sep = " / "))
  note("C-D", "Dunn genes drawn / in Fisher test", paste(length(dunn), length(intersect(dunn, U)), sep = " / "))
  bg <- U   # Venn sets unchanged; fisher_ov() intersects both sets with bg
}

# set names with italic "et al." (published style): ggvenn draws plain text, so its name layer is replaced by plotmath
# labels placed at ggvenn's own coordinates (two-line names via atop()).
PM <- c("current study\n(all tiers)" = 'atop("current study", "(all tiers)")', "current study\n(tier1,2)" = 'atop("current study", "(tier1,2)")',
        "Jungreis et al.\n2016" = 'atop("Jungreis"~italic("et al."), "2016")', "Dunn et al." = '"Dunn"~italic("et al.")')
italicise <- function(p, sets) {
  b <- ggplot_build(p); li <- which(vapply(b$data, function(d) "label" %in% names(d) && all(names(sets) %in% d$label), TRUE))
  if (length(li) != 1 || !all(names(sets) %in% names(PM))) return(p)
  d <- b$data[[li]]; d <- d[d$label %in% names(sets), ]
  p$layers <- p$layers[-li]
  p + annotate("text", x = d$x, y = d$y, label = PM[d$label], parse = TRUE, size = 5.2, hjust = d$hjust, vjust = d$vjust)
}
venn <- function(sets, title = NULL, tcol = "black") {
  ggvenn(sets, fill_color = rep("white", length(sets)), fill_alpha = 0.3, stroke_size = 0.6, set_name_size = 5.2,
         text_size = 5.2, show_percentage = FALSE) + theme_void() +
    labs(title = title) + theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 15, colour = tcol),
                                plot.margin = margin(14, 4, 4, 4), plot.tag = element_text(size = 15, face = "bold")) +
    coord_fixed(clip = "off")   # two-line set names (C, D) were cut at the top otherwise
}
regions <- function(panel, sets) {
  a <- sets[[1]]; b <- sets[[2]]; c <- sets[[3]]; nm <- gsub("\n", " ", names(sets))
  r <- c(sum(!a %in% union(b, c)), sum(!b %in% union(a, c)), sum(!c %in% union(a, b)),
         length(setdiff(intersect(a, b), c)), length(setdiff(intersect(a, c), b)), length(setdiff(intersect(b, c), a)),
         length(Reduce(intersect, sets)))
  lab <- c(paste(nm[1], "only"), paste(nm[2], "only"), paste(nm[3], "only"), paste(nm[1], nm[2]), paste(nm[1], nm[3]),
           paste(nm[2], nm[3]), "all three")
  for (i in seq_along(r)) note(panel, lab[i], r[i])
}
fisher_ov <- function(panel, A, B, lab) {
  A <- intersect(A, bg); B <- intersect(B, bg); k <- length(intersect(A, B))
  m <- matrix(c(k, length(A) - k, length(B) - k, length(bg) - length(A) - length(B) + k), 2, byrow = TRUE)
  f <- fisher.test(m, alternative = "greater")
  note(panel, paste("Fisher vs", lab), sprintf("overlap %d of %d; OR %.2f; p = %.2g", k, length(A), f$estimate, f$p.value))
}
tr <- pr %>% filter(role == "training_in_sample")
mk <- function(lbl) { x <- tr[tr$label == lbl, ]
  list(GBM = x$gene_ID[x$pred_GBM == "YES"], LR = x$gene_ID[x$pred_LR == "YES"], NNET = x$gene_ID[x$pred_NNET == "YES"]) }
sA <- mk("YES"); sB <- mk("NO")
note("A", "positive training genes", sum(tr$label == "YES")); note("B", "negative training genes", sum(tr$label == "NO"))
regions("A", sA); regions("B", sB)
all_t <- unique(sc$gene_ID); t12 <- unique(sc$gene_ID[sc$tier_group %in% c("tier1", "tier2")])
sC <- setNames(list(all_t, jung, dunn), c("current study\n(all tiers)", "Jungreis et al.\n2016", "Dunn et al."))
sD <- setNames(list(t12, jung, dunn), c("current study\n(tier1,2)", "Jungreis et al.\n2016", "Dunn et al."))
note("C", "current study genes", length(all_t)); note("D", "tier 1-2 genes", length(t12))
if (UNIV == "catalogue") stopifnot(all(all_t %in% bg))
regions("C", sC); regions("D", sD)
fisher_ov("C", all_t, jung, "Jungreis 2016 (PhyloCSF)"); fisher_ov("C", all_t, dunn, "Dunn (ribosome profiling)")
fisher_ov("D", t12, jung, "Jungreis 2016 (PhyloCSF)"); fisher_ov("D", t12, dunn, "Dunn (ribosome profiling)")
pg <- (venn(sA, "Conserved SCR\nPositive set", "darkgreen") + labs(tag = "A") |
       venn(sB, "Pseudoextensions\nNegative set", "darkred") + labs(tag = "B")) /
      (italicise(venn(sC), sC) + labs(tag = "C") | italicise(venn(sD), sD) + labs(tag = "D"))
ggsave(page, pg, width = 10, height = 10)
ggsave(sub("\\.pdf$", ".png", page), pg, width = 10, height = 10, dpi = 150)
write.table(bind_rows(nums), file.path(out, "S08_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "S08_sessionInfo.txt"))
message("S4 written to ", out)
