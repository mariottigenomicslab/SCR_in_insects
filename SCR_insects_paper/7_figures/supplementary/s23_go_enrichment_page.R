#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S23 (manuscript layout): GO biological-process enrichment of high-score SCR genes (tiers 1-2),
# simplified (cutoff 0.65) and drawn as an enrichment map (30 categories).
# Category: figure regeneration for any analysis version (faithful port; enrichment recomputed for the version's tiers).
#
# Port of final_paper_figures.Rmd l.4560-4592 (gene groups) and l.6285-6566 (enrichGO, simplify, emapplot "GO_BP_umap").
#   high     transcripts of the run's T3 in tiers 1-2 (15-point score 12/8/4, or T3 tier_group when it carries score_max),
#            kept only if the extension length is known and shorter than the annotated 3'UTR (notebook utr_lengths rule);
#            extension lengths = <run>/c05_ml/extension_lengths.tsv (v1: the GTF lengths; revision: S16-corrected)
#   universe genes of the Ribo-seq FPKM table used in v1 (data/inputs/fig5_upstream/slenoproteins_..._FPKM_with_filtering.tsv,
#            8,338 genes) - the ORIGINAL universe is reused for every version (user instruction 2026-12-03)
#   test     clusterProfiler::enrichGO(keyType "ENSEMBL" = FlyBase IDs, ont BP, pvalueCutoff 0.05, qvalueCutoff 0.05,
#            readable TRUE); simplify(cutoff 0.65, by p.adjust, select_fun min); pairwise_termsim; emapplot(showCategory 30)
#   keep     (user request 2026-12-16, presentation change, DECISIONS S39) terms in KEEP_TERMS that are significant in the
#            full enrichment but were merged away by simplify() are put back and drawn in addition to the 30 top terms:
#            GO:0045893 "positive regulation of DNA-templated transcription" (shown in v1 S23; in V06 its genes are a
#            subset of two broader retained terms, so simplify dropped it). Enrichment statistics are unchanged.
#   Annotation: the org.Dm.eg.db / GO.db versions of the project library are recorded in S23_sessionInfo.txt; v1 used
#            clusterProfiler 4.16.0 (docs/REPRODUCIBILITY_MAP.tsv) - term sets can differ with database releases.
# Usage: Rscript --vanilla workflow/figures/suppl/s23_go_enrichment_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S23_<tag>.pdf/.png, S23_GO_BP_high.tsv (full), S23_GO_BP_high_simplified.tsv, S23_numbers.tsv
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(data.table); library(clusterProfiler)
  library(enrichplot); library(org.Dm.eg.db) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S23_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
nums <- list(); note <- function(item, value) nums[[length(nums) + 1]] <<- data.frame(item, value = as.character(value))
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
sc <- sc[sc$how_many_models_predicted != 0, ]
u3 <- read.table(file.path(WP, "data/inputs/curated_repo/tables/3utrs_length"), col.names = c("length_three_utr", "transcript_id"))
ext <- read.delim(file.path(run, "c05_ml/extension_lengths.tsv")); names(ext) <- c("transcript_id", "second_orf_length")
cds <- read.delim(file.path(WP, "data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv"), header = FALSE)[, 1:2]
names(cds) <- c("transcript_id", "gene_ID")
g <- merge(merge(u3, ext, "transcript_id"), cds, "transcript_id") %>% filter(!is.na(second_orf_length), length_three_utr - second_orf_length > 0)
high_tx <- sc$transcript_id[sc$tier_group %in% c("tier1", "tier2")]
high <- unique(na.omit(g$gene_ID[g$transcript_id %in% high_tx]))
# release: the 8,338 gene IDs of that 463 MB table are shipped as 1_input_data/annotation/S10_GO_universe_genes.tsv
# (unique gene_ID column, in the table's order; source md5 8b25604096b0879c49bf4cd59b65795a)
universe <- unique(fread("1_input_data/annotation/S10_GO_universe_genes.tsv")$gene_ID)
note("tier 1-2 transcripts in T3", length(high_tx)); note("high genes after UTR rule", length(high))
note("universe genes", length(universe)); note("high genes in universe", sum(high %in% universe))
ego <- enrichGO(gene = high, universe = universe, OrgDb = org.Dm.eg.db, keyType = "ENSEMBL", readable = TRUE, ont = "BP",
                pvalueCutoff = 0.05, qvalueCutoff = 0.05)
write.table(as.data.frame(ego), file.path(out, "S23_GO_BP_high.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
note("enriched BP terms", nrow(as.data.frame(ego)))
es <- simplify(ego, cutoff = 0.65, by = "p.adjust", select_fun = min)
KEEP_TERMS <- c("GO:0045893")  # positive regulation of DNA-templated transcription
top30 <- head(as.data.frame(es)$Description, 30)
readd <- setdiff(intersect(KEEP_TERMS, as.data.frame(ego)$ID), es@result$ID)
if (length(readd)) es@result <- rbind(es@result, ego@result[ego@result$ID %in% readd, ])
es@result <- es@result[order(es@result$p.adjust), ]
show_terms <- unique(c(top30, es@result$Description[es@result$ID %in% KEEP_TERMS]))
note("terms re-added after simplify (KEEP_TERMS)", if (length(readd)) paste(readd, collapse = ",") else "none")
write.table(as.data.frame(es), file.path(out, "S23_GO_BP_high_simplified.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
note("terms after simplify(0.65) incl. re-added", nrow(as.data.frame(es))); note("terms drawn", length(show_terms))
if (nrow(as.data.frame(es)) >= 2) {
  # KEEP_TERMS placement (layout only, user request 2026-12-16, DECISIONS S39): emapplot's Kamada-Kawai layout reads the
  # Jaccard weight as edge LENGTH, so a re-added term that nearly equals its parents is pushed far away. The layout is
  # computed as before (igraph::layout_with_kk, emapplot default) and only the re-added node(s) are then moved just below
  # the mean position of their linked terms (graph neighbours, Jaccard >= 0.2 = emapplot min_edge); no other node moves.
  moved <- es@result$Description[es@result$ID %in% readd]
  kk_keep <- function(g, ...) {
    xy <- igraph::layout_with_kk(g, ...)
    for (k in intersect(moved, igraph::V(g)$name)) {
      i <- which(igraph::V(g)$name == k); nb <- as.integer(igraph::neighbors(g, i))
      if (length(nb)) { xy[i, ] <- c(mean(xy[nb, 1]), mean(xy[nb, 2]) - 0.6)
        note(paste("node moved next to linked terms:", k), paste(igraph::V(g)$name[nb], collapse = "; ")) }
    }
    xy
  }
  p <- emapplot(pairwise_termsim(es), showCategory = show_terms, layout = kk_keep)
  # term labels: emapplot has no size argument in enrichplot 1.28 -> set on the text layer (4.3 mm = 12.2 pt on a 10 in
  # canvas = 8.2 pt at 6.7 in print width); white background (the default is transparent)
  for (i in seq_along(p$layers)) if (grepl("Text|Label", class(p$layers[[i]]$geom)[1])) p$layers[[i]]$aes_params$size <- 4.3
  # label placement only (2026-12-09, layout fix for overlapping labels; node positions unchanged): stronger, longer,
  # seeded ggrepel run (emapplot default: force 1, max.time 0.5 s, unseeded); node coordinates saved for checks
  for (i in seq_along(p$layers)) if (grepl("TextRepel", class(p$layers[[i]]$geom)[1]))
    p$layers[[i]]$geom_params[c("seed", "force", "max.time", "max.iter", "max.overlaps", "box.padding")] <-
      list(1, 3, 10, 1e6, Inf, 0.3)
  write.table(p$data[, c("name", "x", "y")], file.path(out, "S23_node_layout.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  p <- p + theme(text = element_text(size = 14), legend.text = element_text(size = 13), legend.title = element_text(size = 14),
                 plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA))
  ggsave(page, p, width = 10, height = 10, device = cairo_pdf, bg = "white")
  ggsave(sub("\\.pdf$", ".png", page), p, width = 10, height = 10, dpi = 150, bg = "white")
} else note("plot", "not drawn: fewer than 2 terms")
write.table(bind_rows(nums), file.path(out, "S23_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "S23_sessionInfo.txt"))
message("S23 written to ", out)
