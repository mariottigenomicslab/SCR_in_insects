#!/usr/bin/env Rscript
# =============================================================================================================
# build_supplementary_tables.R - Supplementary Tables T1-T15, T17 and T18 of the revised paper, for one analysis version.
#
# FOR THE READER
#   Files carry the table numbers of the paper (see PAPER below). Screen tables are recomputed from raw counts (step 5);
#   primer, proteomics, luciferase and termination-site tables are fixed tables (1_input_data/metadata/).
#   T16 (error rates of the peptide search) cannot be recomputed from this release and is given only in the paper.
#   The published Excel file is not read. Captions: 8_tables/captions.tsv; column definitions: 8_tables/columns.tsv.
# Category: tables of the revised paper. Nothing is refitted: every value is read from the version's tables.
# Usage (from SCR_insects_paper/):
#   Rscript --vanilla 8_tables/1_supplementary_tables.R
# Output: results/8_tables/T1.tsv ... T18.tsv, without T16 (paper numbers), captions.tsv, MISSING.txt (if any)
#   (refuses to overwrite). The Excel file is assembled by 8_tables/2_tables_to_excel.py.
# =============================================================================================================
suppressPackageStartupMessages(library(dplyr))
# ---- inputs (release) -----------------------------------------------------------------------------------------
# Release copy: the only changes from the working project's paper/R/build_supplementary_tables.R are the input
# locations below (this release's results of steps 2-4 instead of the working project's version folder).
source("config/paths.R")
S3 <- file.path(RESULTS, "3_readthrough_prediction")
IN <- list(
  excluded = EXCLUDED_DATASETS,
  heldout  = file.path(S3, "cross_validation/heldout_probs.tsv.gz"),      # held-out predictions, 5 x 5 CV (step 3.1)
  folds    = file.path(S3, "cross_validation/folds.tsv"),
  validation_agreement = file.path(S3, "catalogue/validation_agreement.tsv"),
  T3 = file.path(S3, "catalogue/scored_candidates_T3.tsv"), T5 = file.path(RESULTS, "4_readthrough_score/tier_precision_T5.tsv"),
  T6 = TABLE_INPUTS$localisation_changes,                                 # from Suppl. Fig. S18 (not yet in the release)
  compare = TABLE_INPUTS$compare_with_GSE99920)                           # step 6: same pipeline WITH GSE99920
CONF <- IN
META <- TABLE_INPUTS$metadata; SCREEN <- TABLE_INPUTS$screen
OUT <- file.path(RESULTS, "8_tables")
if (exists("TABLE_OVERRIDE")) {          # paper build: same code on the working project's tables
  OUT <- TABLE_OVERRIDE$OUT; SCREEN <- TABLE_OVERRIDE$screen
  for (k in c("heldout", "folds", "validation_agreement", "T3", "T5", "T6", "compare")) IN[[k]] <- TABLE_OVERRIDE[[k]]
  CONF <- IN }
if (dir.exists(OUT)) stop("STOP: ", OUT, " exists (no overwriting)")
dir.create(OUT, recursive = TRUE)
flat <- function(x) { x[] <- lapply(x, function(v) if (is.character(v)) trimws(gsub("[\r\n]+", " ", v)) else v); x }   # line breaks in cells -> space
# Files carry the paper's table numbers; inside this script the blocks keep their first names (left) .
PAPER <- c(T3 = "T13", T4 = "T14", T5 = "T15", T6 = "T4", T7 = "T6", T9 = "T5", T10 = "T9", T11 = "T10", T12 = "T11")
paper <- function(n) if (n %in% names(PAPER)) PAPER[[n]] else n
w <- function(x, n, file = paper(n)) write.table(flat(x), file.path(OUT, paste0(file, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
missing <- character(0); miss <- function(n, why) { missing <<- c(missing, paste0(n, ": ", why)); cat("  ", n, "PENDING -", why, "\n") }
rdv <- function(f) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
meta <- function(f, ...) read.delim(file.path(META, f), check.names = FALSE, quote = "", comment.char = "", colClasses = "character", ...)
captions <- read.delim("8_tables/captions.tsv", quote = "", stringsAsFactors = FALSE)
genes <- rdv(TABLE_INPUTS$flybase_genes)                                  # FlyBase r5.57 symbol and full name
txg <- rdv(TABLE_INPUTS$flybase_transcripts)
# Symbols: the established symbol of each FBgn (1_input_data/metadata/T3_symbols_established.tsv, the names used in the
# manuscript); FlyBase r5.57 symbol only where none is established (64 genes). Full names: r5.57 fullname, with the
# documented override of gene_name_override (FBgn0003997 = hid: r5.57 fullname is "Wrinkled", see metadata README).
est <- rdv(file.path(META, "T3_symbols_established.tsv"))
named <- function(x) {                                                    # symbol and gene_name of x$gene_ID
  i <- match(x$gene_ID, genes$gene_ID); stopifnot(!anyNA(i), all(txg$gene_ID[match(x$transcript_id, txg$transcript_id)] == x$gene_ID))
  j <- match(x$gene_ID, est$gene_ID); stopifnot(!anyNA(j))
  sym <- ifelse(est$symbol[j] != "", est$symbol[j], genes$symbol[i])
  nm  <- ifelse(est$gene_name_override[j] != "", est$gene_name_override[j], genes$gene_name[i])
  x$symbol <- sym; x$gene_name <- nm; x }

# ---- T1: datasets and libraries ------------------------------------------------------------------------------
smp <- rdv(file.path(WP, "config/upstream_samples.tsv")); dup <- rdv(file.path(WP, "config/excluded_duplicate_samples.tsv"))
ribo <- smp %>% filter(library_type == "ribo", used_in_features_v1 == "yes") %>%
  anti_join(dup, by = c("project", "sample")) %>% filter(!project %in% CONF$excluded)
n_lib <- ribo %>% count(project, name = "n_unique_libraries")
t1 <- meta("T1.tsv", skip = 1)
t1$project <- paste0(sub("^\\(?([A-Za-z]+).*", "\\1", trimws(t1$ref)), sub(".*(\\d{4}).*", "\\1", t1$ref))   # "(Dunn et al. 2013)" -> Dunn2013
t1 <- t1 %>% filter(!is.na(`GEO number`))
stopifnot(all(n_lib$project %in% t1$project))
t1 <- t1 %>% left_join(n_lib, by = "project") %>%
  mutate(status = ifelse(project %in% CONF$excluded, "excluded (DECISIONS S24)", ifelse(is.na(n_unique_libraries), "not used", "used"))) %>%
  filter(status == "used") %>% select(-project, -status, -`Number of samples (only ribo)`) %>%
  relocate(n_unique_libraries, .after = Digestion) %>% rename(`Number of Ribo-Seq libraries used` = n_unique_libraries)
t1$PMID <- as.numeric(t1$PMID)
w(t1, "T1"); cat("  T1:", nrow(t1), "datasets,", sum(t1$`Number of Ribo-Seq libraries used`), "libraries\n")

# ---- T2 and T4: held-out performance (A1w 5 x 5 CV; genes with extension reads) --------------------------------
perf <- function(hf, ff) {
  fo <- rdv(ff); fo <- fo[!fo$zero, ]; y <- setNames(fo$y == "YES", fo$gene_ID)
  h <- read.delim(gzfile(hf), stringsAsFactors = FALSE)
  if ("strategy" %in% names(h)) h <- h[h$strategy == "A1w", ]
  h <- h[h$gene_ID %in% names(y), ]
  # per gene: share of its 5 held-out calls that say SCR (as release step 3.5 / fsc_evaluate.R)
  bind_rows(lapply(c("GBM", "LR", "NNET"), function(m) { x <- h[h$model == m, ]
    cb <- tapply(x$prob >= .5, x$gene_ID, mean); t <- y[names(cb)]
    data.frame(Model = m, `Accuracy (%)` = 100 * (sum(cb[t]) + sum(1 - cb[!t])) / length(t),
               `Sensitivity (%)` = 100 * mean(cb[t]), `Specificity (%)` = 100 * (1 - mean(cb[!t])),
               `Conserved SCR genes` = sum(t), `Ultrastop genes` = sum(!t), check.names = FALSE) })) %>%
    mutate(across(ends_with("(%)"), ~ sprintf("%.2f", .x))) }
if (file.exists(CONF$heldout)) {
  t2 <- perf(CONF$heldout, CONF$folds)
  if (length(CONF$compare)) {                     # extra blocks (V06): first column says which analysis
    t2 <- bind_rows(cbind(Analysis = "Final analysis, GSE99920 excluded", t2),
                    bind_rows(lapply(names(CONF$compare), function(k) cbind(Analysis = k, perf(CONF$compare[[k]][1], CONF$compare[[k]][2]))))) }
  t2 <- t2[setdiff(names(t2), c("Conserved SCR genes", "Ultrastop genes"))]   # columns of the paper's table
  names_paper <- sub(" \\([0-9]+ libraries\\)$", "", t2$Analysis); if (length(names_paper)) t2$Analysis <- names_paper
  w(t2, "T2"); cat("  T2: accuracy", paste(t2$`Accuracy (%)`, collapse = " / "), "\n")
} else { miss("T2", paste("no held-out predictions:", CONF$heldout)) }
va <- IN$validation_agreement
if (file.exists(va)) {
  t4 <- rdv(va) %>% filter(how_many_models_predicted > 0) %>%
    transmute(`How many models predicted` = how_many_models_predicted, `Total number of positive predictions` = round(n, 1),
              `True positive` = round(positives, 1), `False positive` = round(negatives, 1), Precision = sprintf("%.3f", precision))
  w(t4, "T4") } else miss("T4", paste("missing", va))

# ---- T3: the atlas, published layout ---------------------------------------------------------------------------
t3f <- IN$T3
if (file.exists(t3f)) {
  k <- rdv(t3f)
  seqt <- rdv(file.path(WP, "data/inputs/figures/table_for_r_with_all_sequences_with_more_info.tsv")) %>%
    mutate(stop = substr(rna_seq, nchar(rna_seq) - 2, nchar(rna_seq))) %>% select(transcript_id, region, stop) %>%
    tidyr::pivot_wider(names_from = region, values_from = stop, values_fn = function(v) v[1])
  t3 <- k %>% left_join(seqt, by = "transcript_id") %>% select(-any_of(c("symbol", "gene_name"))) %>% named() %>%
    transmute(gene_ID, transcript_id, stop_codon_CanonicalORF = main_orf, stop_codon_SCRextension = second_orf,
      length_CanonicalORF = length_main_orf, gene_name, symbol, length_SCRextension = length_second_orf,
      stop_codon_identity_nt_CanonicalORF = stop_codon_identity_nt.main, seq_identity_nt_CanonicalORF = seq_identity_nt.main,
      seq_identity_prot_CanonicalORF = seq_identity_prot.main, stop_codon_identity_nt_SCRextension = stop_codon_identity_nt.second,
      seq_identity_nt_SCRextension = seq_identity_nt.second, seq_identity_prot_SCRextension = seq_identity_prot.second,
      mean_spanning_stop_codon, mean_spanning_stop_codon_in_frame,
      Conserved_SCR = ifelse(Jungreis_predicted %in% c(TRUE, "TRUE"), "Conserved", "non Conserved"),
      gbm_predicted, nnet_predicted, lg_predicted, how_many_models_predicted,
      GC3_CanonicalORF = GC3_main, GC3_SCRextension = GC3_second, CAI_CanonicalORF = CAI_main, CAI_SCRextension = CAI_second,
      fold_change, second_length_score = second_orf_length_score,
      SC_CanonicalORF_conservation_score = SC_main_conservation_score, SC_SCRextension_conservation_score = SC_second_conservation_score,
      mean_spanning_stop_codon_score, mean_spanning_stop_codon_in_frame_score,
      GC3_CanonicalORF_score = GC3_main_score, GC3_SCRextension_score = GC3_second_score,
      CAI_CanonicalORF_score = CAI_main_score, CAI_SCRextension_score = CAI_second_score,
      seq_identity_nt_SCRextension_score = `seq_identity_nt.second_score`, seq_identity_prot_SCRextension_score = `seq_identity_prot.second_score`,
      fold_change_score, final_score, tier_group) %>% arrange(desc(final_score), gene_ID)
  stopifnot(nrow(t3) == nrow(k), ncol(t3) == 40)
  w(t3, "T3"); cat(sprintf("  T3: %d genes; stop codons known for %d; gene names for %d\n", nrow(t3),
                           sum(!is.na(t3$stop_codon_CanonicalORF)), sum(!is.na(t3$gene_name))))
} else miss("T3", paste("missing", t3f))

# ---- T5: tier precision ----------------------------------------------------------------------------------------
t5f <- IN$T5; hof <- file.path(RESULTS, "4_readthrough_score/heldout_controls_by_tier.tsv")
if (file.exists(t5f) && file.exists(hof) && file.exists(IN$T3)) {
  p <- rdv(t5f); h <- rdv(hof); h <- h[match(sub("tier", "", p$tier_group), h$tier), ]; stopifnot(!anyNA(h$tier))
  # One table: tier precision and the distribution of the held-out control genes (counts u, c: means of the CV repeats).
  k <- rdv(IN$T3); g <- factor(k$tier_group, p$tier_group); cons <- k$Jungreis_predicted %in% c(TRUE, "TRUE")
  nc <- as.vector(table(g[cons])); no <- as.vector(table(g[!cons])); u <- h$ultrastop; cc <- h$conserved
  stopifnot(nc + no == p$n_genes)
  tt <- data.frame(Tier = sub("tier", "tier ", p$tier_group), n = p$n_genes, prec = sprintf("%.1f", 100 * p$estimated_precision),
                   a = nc, b = no, u = u, c = cc, us = sprintf("%.1f", 100 * u / (u + cc)), cs = sprintf("%.1f", 100 * cc / (u + cc)))
  tt[] <- lapply(tt, as.character)
  tt <- rbind(tt, c("not in a tier", "", "", "", "", h$ultrastop_total[1] - sum(u), h$conserved_total[1] - sum(cc), "", ""),
                  c("total", sum(nc + no), "", sum(nc), sum(no), h$ultrastop_total[1], h$conserved_total[1], "", ""))
  names(tt) <- c("Tier", "N genes", "Estimated precision (%)", "Conserved SCR genes (catalogue)", "Other non-conserved genes (catalogue)",
                 "Ultrastop controls (u)", "Conserved controls, held-out (c)", "Ultrastop share u/(u+c) (%)", "Conserved share c/(u+c) (%)")
  w(tt, "T5")
} else miss("T5", paste("missing", t5f, "or", hof))

# ---- T3: classification at reduced footprint coverage (step 6) --------------------------------------------------
f3 <- file.path(RESULTS, "6_robustness_analyses/coverage_thinning/detection_limit_summary.tsv")
if (file.exists(f3)) {
  d <- rdv(f3)
  w(data.frame(footprints_retained_pct = d$pct_reads_kept, model = d$model, gene_copies = d$copies, median_CDS_density = d$median_cds_density_classifiable,
               classifiable_pct = d$pct_classifiable, classifiable_SCR_pct = d$pct_pos_classifiable, classifiable_ultrastop_pct = d$pct_neg_classifiable,
               AUC = d$auc, AUC_min = d$auc_rep_min, AUC_max = d$auc_rep_max, sensitivity_pct = d$sensitivity, specificity_pct = d$specificity), "T3", "T3")
} else miss("T3", paste("missing", f3, "(run step 6)"))

# ---- T12, T18: typed tables; T17: RT-qPCR measurements ----------------------------------------------------------
w(meta("rtqpcr_primers.tsv"), "T12", "T12")
w(meta("reporter_termination_sites.tsv"), "T18", "T18")
q <- read.csv(file.path(WP, "data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv"), check.names = FALSE, colClasses = "character")
# the "no insert" rows of the source file number the four codons 1-4
ni <- q$set == "no insert"; q$construct[ni] <- c("CGA", "TAA", "TGA", "TAG")[as.integer(q$construct[ni])]
stopifnot(!anyNA(q$construct))
w(data.frame(cells = q$cell, element = q$set, construct = q$construct, replicate = q$rep, Rluc = q$rluc, Cq_Rluc = q$Cq_Rluc, Cq_GFP = q$Cq_GFP,
             Cq_reference_geomean = q$Cq_HKgeo, mRNA_relative_to_GFP = sprintf("%.6g", 2^(as.numeric(q$Cq_GFP) - as.numeric(q$Cq_Rluc)))), "T17", "T17")

# ---- T6: localisation shifts (genes selected by Suppl. Fig. S18), with annotation and all DeepLoc probabilities ------
t6f <- IN$T6
if (file.exists(t6f) && file.exists(t3f)) {
  ch <- rdv(t6f)
  L <- c("Cytoplasm", "Nucleus", "Extracellular", "Cell.membrane", "Mitochondrion", "Endoplasmic.reticulum", "Lysosome.Vacuole", "Golgi.apparatus", "Peroxisome")
  prob <- function(f, sfx) { d <- read.csv(f); d <- d[, c("Protein_ID", L)]; names(d)[-1] <- paste0(L, "_", sfx); d }
  pr <- merge(prob(TABLE_INPUTS$deeploc_canonical, "canonical"), prob(TABLE_INPUTS$deeploc_extended, "extended"), by = "Protein_ID")
  i <- match(paste0(ch$gene_ID, "__", ch$transcript_id), pr$Protein_ID); stopifnot(!anyNA(i))
  t6 <- cbind(ch, pr[i, -1]) %>% named()
  t6$Conserved_SCR <- t3$Conserved_SCR[match(t6$gene_ID, t3$gene_ID)]; stopifnot(!anyNA(t6$Conserved_SCR))
  # the stored top probabilities must be the maxima of the probabilities added here
  stopifnot(all.equal(apply(t6[paste0(L, "_canonical")], 1, max), t6$max_canonical_localization_value, check.attributes = FALSE),
            all.equal(apply(t6[paste0(L, "_extended")], 1, max), t6$max_extended_localization_value, check.attributes = FALSE))
  w(t6[, c("gene_ID", "transcript_id", "gene_name", "symbol", "tier_group", "Conserved_SCR", "max_canonical_localization",
           "max_canonical_localization_value", "max_extended_localization", "max_extended_localization_value",
           "Signals_canonical", "Signals_extended", paste0(L, "_canonical"), paste0(L, "_extended"))], "T6")
} else miss("T6", paste("missing", t6f, "(run the S18 figure for this analysis)"))

# ---- T1 as in the paper: the excluded study is listed too, with the footnote marks used by the caption --------------
local({
  f1 <- file.path(OUT, "T1.tsv"); t1 <- read.delim(f1, check.names = FALSE, quote = "", colClasses = "character")
  names(t1)[names(t1) == "Number of Ribo-Seq libraries used"] <- "Number of samples used (only ribo)"
  part <- c(GSE83616 = "11 (out of 14)", GSE106697 = "10 (out of 11)")          # studies used in part
  i <- match(names(part), t1[["GEO number"]]); stopifnot(!anyNA(i))
  t1[["Number of samples used (only ribo)"]][i] <- part; t1[["GEO number"]][i] <- paste0(names(part), "^")
  ex <- meta("T1_excluded_study.tsv")[names(t1)]; k <- match("GSE147619", t1[["GEO number"]])
  write.table(rbind(t1[seq_len(k), ], ex, t1[-seq_len(k), ]), f1, sep = "\t", quote = FALSE, row.names = FALSE)
})

# ---- T7, T9: reporter screen, recomputed from the raw counts (step 5) -------------------------------------------
for (n in c("T7", "T9")) {
  f <- file.path(SCREEN, c(T7 = "T7_hits.tsv", T9 = "T9_screen.tsv.gz")[[n]])
  if (!file.exists(f) || !file.exists(file.path(SCREEN, "T9_screen.tsv.gz"))) { miss(n, paste("missing", f, "(run step 5)")); next }
  x <- read.delim(f, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  w(x, n) }

# ---- T8, T10-T12: static tables (published values, unchanged) ----------------------------------------------------
w(meta("T8.tsv", skip = 1), "T8"); w(meta("T10.tsv", skip = 1), "T10")
t11 <- meta("T11.tsv", skip = 1, header = FALSE); names(t11) <- c("primer", "sequence"); w(t11, "T11")
w(meta("T12.tsv"), "T12")
invisible(file.copy(file.path("8_tables", "captions.tsv"), file.path(OUT, "captions.tsv")))   # captions of the paper, unchanged
if (length(missing)) { writeLines(missing, file.path(OUT, "MISSING.txt")); stop("table(s) without input: ", paste(missing, collapse = "; ")) }
cat("Suppl. tables ->", OUT, if (length(missing)) paste0("(", length(missing), " PENDING)") else "(complete)", "\n")

# ---- T7 "Cluster on heatmap": cluster of the gene in Figure 5 (step 7; two-block layout, 8 clusters). Empty = not in the heatmap.
local({
  tb <- file.path(Sys.getenv("SCR_RESULTS", "results"), "8_tables")
  cf <- file.path(Sys.getenv("SCR_RESULTS", "results"), "7_figures/figure5/two_block/tables/figure5_track_data.tsv")
  t7f <- file.path(tb, "T6.tsv")
  if (!file.exists(t7f)) return(invisible())
  if (!file.exists(cf)) stop("Table T7 needs Figure 5 (run 7_figures/figure5/run_figure5.sh first): ", cf)
  t7 <- read.delim(t7f, check.names = FALSE, quote = "", colClasses = "character"); ra <- read.delim(cf)
  k <- sub("C", "", ra$cluster)[match(t7$gene_ID, ra$gene_ID)]; t7[["Cluster on heatmap"]] <- ifelse(is.na(k), "", k)
  write.table(t7, t7f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("  T6: Cluster on heatmap set from Figure 5 (", sum(!is.na(k)), "of", nrow(t7), "rows in the heatmap)\n")
  # T7: the genes of the Figure 5 heatmap, one row per gene in heatmap order
  d <- read.delim(file.path(dirname(cf), "figure5_track_data.tsv")); d <- d[order(d$row), ]
  cc <- read.delim("1_input_data/metadata/figure5_cluster_categories.tsv"); cl <- as.integer(sub("C", "", d$cluster))
  yn <- function(x) ifelse(x %in% c(TRUE, "TRUE"), "yes", "no")
  sc <- c(`0` = "untested", `1` = "not significant", `2` = "significant in 1 replicate", `3` = "significant in 2 replicates")
  write.table(data.frame(gene_ID = d$gene_ID, symbol = d$symbol, block = paste(d$block, "translation"), cluster = cl,
      cluster_category = cc$cluster_category[match(cl, cc$cluster)], heatmap_row = d$row, SCR_score = d$final_score, conserved_SCR = yn(d$conserved),
      conserved_Ribo_MS = yn(d$three_methods), protein_extension_conservation = sprintf("%.3f", d$protein_conservation),
      extension_length_nt = d$extension_nt, median_disorder_AIUPred = sprintf("%.3f", d$mean_disorder),
      screening = ifelse(is.na(d$screening), "untested", sc[as.character(d$screening)]), validated = yn(d$validated)), file.path(tb, "T7.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
})
