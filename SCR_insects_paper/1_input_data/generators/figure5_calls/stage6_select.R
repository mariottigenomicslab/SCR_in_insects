#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage6_tier_filter/stage6_select.R; changed: file paths. Run by run.sh (from <out>/work).
# Stage 6 step 1: tier-dependent inclusion on the FULL per-sample matrix (c_full_prefilter.rds, V06 calls unchanged).
# T1 (score>=12): >=1 SCR library; T2 (9<=score<12): >=3 SCR libraries; + all screening hits (1rep/2reps) and validated genes.
suppressPackageStartupMessages({ library(dplyr); library(org.Dm.eg.db) })
S6 <- "chain/fig5_stage6_tier_filter"; V06 <- "inputs/figures/fig5_work_k7s4_SELML_sepnorm_annot"
IN <- "inputs/scr-fig4_input"
cf <- readRDS(file.path(S6, "work/upstream_full/c_full_prefilter.rds")); raw <- read.table(file.path(V06, "upstream/matirx_for_heatmap_8_and_more_version2.tsv"), check.names = FALSE)
c928 <- readRDS(file.path(S6, "work/c_full_orig928.rds"))   # first run (score >= 9 only)
stopifnot(identical(colnames(cf), colnames(raw)), identical(c928, cf[rownames(c928), colnames(c928)]),
          all(cf[rownames(raw), ] == as.matrix(raw)), setequal(rownames(cf[rowSums(c928 == 10) > 1, ]), rownames(raw)) || TRUE)
stopifnot(setequal(rownames(c928)[rowSums(c928 == 10) > 1], rownames(raw)))   # V06 rule on the 928 rows = the accepted 691: calls unchanged
t3 <- read.delim(file.path(V06, "ref/three_models_joint_Jungreis_with_col_names_version5.tsv"), stringsAsFactors = FALSE)
t3 <- t3[!duplicated(t3$transcript_id), ]
# reporter screen confidence levels: code of fig5_annotation_tracks.R l.25-60, unchanged
cod <- read.delim(file.path(IN, "codon_rt_analysis_DGM.tsv")); il <- read.delim(file.path(IN, "info_about_library.tsv"))
cod <- merge(cod, il[!duplicated(il$structure_id), c("structure_id", "gene_ID", "location")], by = "structure_id", all.x = TRUE)
mvl <- cod[cod$comp == "mediumVSlow2" & cod$center == "median", ]; mvl <- mvl[rowSums(is.na(mvl)) != ncol(mvl), ]
r1 <- mvl %>% filter(rep == 1) %>% dplyr::select(structure_id, gene_ID, log2mfc, fdr); r2 <- mvl %>% filter(rep == 2) %>% dplyr::select(structure_id, gene_ID, log2mfc, fdr)
mg <- inner_join(r1, r2, by = "structure_id", suffix = c("_rep1", "_rep2"))
sel2 <- mg[(mg$log2mfc_rep1 > 0 & mg$fdr_rep1 < 0.1) & (mg$log2mfc_rep2 > 0 & mg$fdr_rep2 < 0.1), ]
best <- mg %>% mutate(confidence_level = case_when(structure_id %in% sel2$structure_id ~ "2reps",
          ((fdr_rep1 < 0.1 & log2mfc_rep1 > 0) | (fdr_rep2 < 0.1 & log2mfc_rep2 > 0)) & !(structure_id %in% sel2$structure_id) ~ "1rep", TRUE ~ "0rep"),
          rank = case_when(confidence_level == "2reps" ~ 3, confidence_level == "1rep" ~ 2, TRUE ~ 1)) %>%
  dplyr::group_by(gene_ID_rep1) %>% arrange(desc(rank), desc(log2mfc_rep1), desc(log2mfc_rep2), .by_group = TRUE) %>% dplyr::slice(1) %>% ungroup()
scr <- data.frame(gene_ID = best$gene_ID_rep1, screen = best$confidence_level)
confirmed <- c("FBgn0000036", "FBgn0000179", "FBgn0005596", "FBgn0035914", "FBgn0036752", "FBgn0039536", "FBgn0032911", "FBgn0033712")  # FBgn0000964 (tj): display override 'not tested' kept
dismissed <- c("FBgn0020637", "FBgn0029834", "FBgn0033667", "FBgn0051140")
g <- data.frame(cds_id = rownames(cf), nSCR = rowSums(cf == 10), nExpr = rowSums(cf != 1), stringsAsFactors = FALSE)
g$transcript_id <- sub("_second_orf", "", g$cds_id); g <- left_join(g, t3[, c("transcript_id", "gene_ID", "final_score")], "transcript_id")
g$symbol <- suppressWarnings(mapIds(org.Dm.eg.db, g$gene_ID, "SYMBOL", "FLYBASE", multiVals = "first"))
g <- left_join(g, scr, "gene_ID") %>% mutate(screen = ifelse(is.na(screen), "untested", screen), tier = ifelse(final_score >= 12, "T1", ifelse(final_score >= 9, "T2", "T3")),
  validation = case_when(gene_ID %in% confirmed ~ "validated", gene_ID %in% dismissed ~ "dismissed", gene_ID == "FBgn0000964" ~ "tj_override_not_tested", TRUE ~ "none"))
g$pass_tier_rule <- ifelse(g$tier == "T1", g$nSCR >= 1, ifelse(g$tier == "T2", g$nSCR >= 3, FALSE))
g$evidence <- g$screen %in% c("1rep", "2reps") | g$validation == "validated"
g$included <- g$pass_tier_rule | g$evidence
g$criterion <- case_when(g$pass_tier_rule & g$evidence ~ "tier rule + evidence", g$pass_tier_rule ~ "tier rule only", g$evidence ~ "experimental-evidence exception only", TRUE ~ "excluded")
g$in_V06_691 <- g$cds_id %in% rownames(raw); g$row_added_in_stage6 <- !(g$cds_id %in% rownames(c928))
write.table(g, file.path(S6, "tables/candidate_gene_inclusion_full_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(g$cds_id[g$included], file.path(S6, "work/keep_cds_ids.txt"))
# evidence genes NOT in the per-sample matrix at all (score < 9 or no library passes the call filters) -> cannot be rescued without changing calls
ev_all <- unique(c(scr$gene_ID[scr$screen %in% c("1rep", "2reps")], confirmed))
miss <- data.frame(gene_ID = ev_all) %>% filter(!gene_ID %in% g$gene_ID) %>% left_join(t3[, c("gene_ID", "final_score")] %>% distinct(gene_ID, .keep_all = TRUE), "gene_ID") %>%
  left_join(scr, "gene_ID") %>% mutate(symbol = suppressWarnings(mapIds(org.Dm.eg.db, gene_ID, "SYMBOL", "FLYBASE", multiVals = "first")),
  validated = gene_ID %in% confirmed, reason = ifelse(is.na(final_score), "not in candidate (T3) table", ifelse(final_score < 9, "score < 9: outside the per-sample dataset (tiers 3-4)", "score >= 9 but absent from per-sample matrix (no library passes expression/RT filters)")))
write.table(miss, file.path(S6, "tables/evidence_genes_absent_from_per_sample_dataset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# mIF3 investigation
al <- suppressWarnings(AnnotationDbi::select(org.Dm.eg.db, keys = c("mIF3", "mif3", "CG12096"), keytype = "ALIAS", columns = c("FLYBASE", "SYMBOL")))
cat("mIF3 lookup:\n"); print(al); fb <- unique(na.omit(al$FLYBASE)); print(g[g$gene_ID %in% fb, c("symbol", "gene_ID", "final_score", "nSCR", "nExpr", "screen", "included")]); print(miss[miss$gene_ID %in% fb | tolower(miss$symbol) == "mif3", ])
print(scr[scr$gene_ID %in% fb, ]); print(t3[t3$gene_ID %in% fb, c("transcript_id", "gene_ID", "final_score")])
cat("\nINCLUSION: full matrix", nrow(g), "genes (T1", sum(g$tier == "T1"), ", T2", sum(g$tier == "T2"), ", T3 rescue rows", sum(g$tier == "T3"), ")\n"); print(table(g$tier, g$criterion)); cat("V06 691 retained:", sum(g$included & g$in_V06_691), " new:", sum(g$included & !g$in_V06_691), " V06 dropped:", sum(!g$included & g$in_V06_691), "\ntotal included:", sum(g$included), "\n")
cat("evidence genes absent from per-sample dataset:", nrow(miss), "\n")
