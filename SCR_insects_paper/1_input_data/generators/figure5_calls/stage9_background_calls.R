#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage9_background_adjusted_calls/stage9_background_calls.R; changed: file paths, and left out: the comparison after the reference table is saved. Run by run.sh (from <out>/work).
# =============================================================================
# Stage 9 (EXPLORATORY, category 3): single-sample SCR calls calibrated on negative references.
#   REF  existing calls (learned SCR-rate band + coverage + drop-off + footprint position + FPKM >= 0.1)
#   BG1  REF + empirical background percentile of the extension signal (RT_rate) within library x CDS-density bin x extension-length bin
#   BG2  REF + negative-binomial background p-value for the extension footprint count (CDS density, extension length, library, depth)
#   BG3  NB background + coverage, drop-off, footprint-position and FPKM >= 0.1 criteria, WITHOUT the learned SCR-rate bounds
# Backgrounds are fitted separately on ultrastop pseudo-extensions (U) and classifier-rejected genes (R), with zero counts, gene-level 5-fold CV.
# Gene detection = >= 2 libraries with a qualifying call and CDS FPKM >= 10 (the Figure 5 S state). Conserved genes are scored at gene level only.
# Inputs (read-only): C21 per-sample + FPKM tables (V06), stage-7 ultrastop metrics and Leff, stage-8 gene sets, saved df_calls threshold curves.
# Thresholds of the learned criteria are read off the saved predictions (linear interpolation in log FPKM; validated in stage 7), not refitted.
# Run from project root: R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/stage9_background_calls.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(MASS); library(splines); library(ggplot2); library(patchwork) })
set.seed(20261209)
OUT <- "chain/fig5_stage9_background_adjusted_calls"; TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
V <- "inputs"; C21 <- file.path(V, "compute/c21_fig5"); U7 <- "chain/fig5_stage7_call_confidence/ultrastop/tables"
o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds")
blo <- min(o$band$expr_mid); bhi <- max(o$band$expr_mid)
Ls <- fread(file.path(U7, "V2_effective_library_size_calibration.tsv")); Leff <- setNames(Ls$Leff, Ls$Custom.file.name)

# ---- gene sets: identical definitions to stage 8 (s8_background_calibration.R l.20-29) ----
t3 <- fread(file.path(C21, "in/three_sourses_annotation_3UTR_extension.csv"))
flyc <- fread(file.path(C21, "up_inputs/flybase_scr_genes_converted_to_old_version.tsv"))
conserved <- unique(c(flyc$primary_old, t3[!is.na(Transcript.ID.Jungreis.2011) | !is.na(Transcript.ID), Gene.ID]))
mx <- fread("chain/fig5_stage6_tier_filter/tables/candidate_gene_inclusion_full_matrix.tsv")
expsup <- unique(c(t3[!is.na(Transcript.ID.Dunn2013), Gene.ID], mx[screen %in% c("1rep", "2reps") | validation == "validated" | evidence == TRUE, gene_ID],
                   readLines("chain/fig5_stage6_tier_filter/work/evidence_extra_gene_ids.txt")))
pr <- fread(file.path(V, "tables/c05_ml/predictions.tsv")); rej <- pr[role == "prediction" & how_many_models_predicted == 0, gene_ID]
tg <- fread(file.path(V, "tables/c05_ml/training_genes.tsv")); ultra <- tg[class == "NO", gene_ID]
neg_rej <- setdiff(rej, c(conserved, expsup, ultra))
hits <- mx[screen %in% c("1rep", "2reps") | validation == "validated", unique(gene_ID)]
tested_nonhit <- mx[screen == "0rep" & validation != "validated", unique(gene_ID)]

# ---- per gene x library rows (zeros included) ----
tab <- fread(file.path(C21, "FPKM_not_log_ribo_plastid.tsv"), select = c("Custom.file.name", "Sample_category", "transcript_id", "gene_ID", "expression", "length",
  "RT_rate", "drop_off", "percentage_of_non_zero_bp", "index_of_first_nonzero", "first_quartile_of_the_length", "index_of_last_nonzero", "last_quartile_of_the_length"))
fm <- fread(file.path(C21, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"),
            select = c("transcript_id", "Custom.file.name", "orf", "expression", "length"))[orf == "main_orf"]
fm <- unique(fm[, .(transcript_id, Custom.file.name, f_main = as.numeric(expression), len_main = length)], by = c("transcript_id", "Custom.file.name"))
tab <- merge(tab, fm, by = c("transcript_id", "Custom.file.name"), all.x = TRUE)
catmap <- unique(tab[, .(Custom.file.name, category = Sample_category)])
tab[, `:=`(category = Sample_category, len_ext = length, n_ext = expression * length * Leff[Custom.file.name] / 1e9)]
chk_int <- c(ext = mean(abs(tab$n_ext - round(tab$n_ext)) < 1e-6))
tab[, n_ext := round(n_ext)]
tab[, n_main := f_main * len_main * Leff[Custom.file.name] / 1e9]; chk_int["main"] <- mean(abs(tab$n_main - round(tab$n_main)) < 1e-6, na.rm = TRUE)
tab[, pop := fcase(gene_ID %in% conserved, "conserved SCR", gene_ID %in% neg_rej, "classifier-rejected", gene_ID %in% c(hits, tested_nonhit), "screen-tested candidate", default = NA_character_)]
tab <- tab[!is.na(pop)]
keep <- c("Custom.file.name", "category", "transcript_id", "gene_ID", "pop", "expression", "len_ext", "n_ext", "f_main", "RT_rate", "drop_off", "percentage_of_non_zero_bp",
          "index_of_first_nonzero", "first_quartile_of_the_length", "index_of_last_nonzero", "last_quartile_of_the_length")
u <- fread(file.path(U7, "ultrastop_per_library_metrics.tsv.gz"))
u <- u[, .(Custom.file.name, transcript_id, gene_ID, expression, len_ext = len_second, n_ext = n_second, f_main, RT_rate, drop_off, percentage_of_non_zero_bp,
           index_of_first_nonzero, first_quartile_of_the_length, index_of_last_nonzero, last_quartile_of_the_length, pop = "ultrastop pseudo-extension")]
u[, category := catmap$category[match(Custom.file.name, catmap$Custom.file.name)]]
a <- rbind(tab[, ..keep], u[, ..keep])
for (v in c("index_of_first_nonzero", "index_of_last_nonzero")) set(a, j = v, value = suppressWarnings(as.numeric(a[[v]])))
a[is.na(f_main), f_main := 0]
cat("rows:", nrow(a), "| integer counts ext/main (5713 table):", round(chk_int, 4), "\n")

# ---- learned thresholds: interpolation along saved predictions (no refit) ----
dc <- as.data.table(o$df_calls)
cur <- unique(dc[expression > 0, .(expression, RT_min_learned, RT_max_learned, percetagemin_learned, RT_dropoff_max)])[order(expression)]
cur <- cur[, lapply(.SD, mean), by = expression]
ip <- function(v, x) approx(log(cur$expression), cur[[v]], log(pmax(x, 1e-9)), rule = 2)$y
for (v in c("RT_min_learned", "RT_max_learned", "percetagemin_learned", "RT_dropoff_max")) set(a, j = v, value = ip(v, a$expression))
a[, thr_outside_saved := expression > 0 & (expression < min(cur$expression) | expression > max(cur$expression))]
a[, base3 := (percentage_of_non_zero_bp >= percetagemin_learned) & (drop_off <= RT_dropoff_max) & (expression >= 0.1) &
             (first_quartile_of_the_length >= index_of_first_nonzero) & (index_of_last_nonzero >= last_quartile_of_the_length)]
a[is.na(base3), base3 := FALSE]
a[, call := base3 & RT_rate >= RT_min_learned & RT_rate <= RT_max_learned]
a[, S := f_main >= 10]
a[, band_extrap := expression < blo | expression > bhi]
vchk <- merge(a[, .(transcript_id, Custom.file.name, call)], dc[, .(transcript_id, Custom.file.name, st = is_readthrough_in_sample)], by = c("transcript_id", "Custom.file.name"))
uchk <- merge(a[pop == "ultrastop pseudo-extension", .(transcript_id, Custom.file.name, call)], fread(file.path(U7, "ultrastop_per_library_metrics.tsv.gz"),
              select = c("transcript_id", "Custom.file.name", "is_readthrough_in_sample")), by = c("transcript_id", "Custom.file.name"))
val <- data.table(check = c("REF calls vs stored df_calls (rows in both)", "REF calls vs ultrastop session calls"),
                  rows = c(nrow(vchk), nrow(uchk)), identical = c(sum(vchk$call == vchk$st), sum(uchk$call == as.logical(uchk$is_readthrough_in_sample))))
print(val)

# ---- covariates ----
a[, `:=`(logF = log(f_main + 0.1), logL = log(len_ext), logD = log(Leff[Custom.file.name]))]
a[, lib := factor(Custom.file.name)]
fbrk <- c(-Inf, 1, 10, 30, 100, Inf); flab <- c("<1", "1-10", "10-30", "30-100", ">100")
lbrk <- c(0, 30, 60, 150, Inf); llab <- c("<=30", "31-60", "61-150", ">150")
a[, `:=`(fbin = cut(f_main, fbrk, flab), lbin = cut(len_ext, lbrk, llab))]

if (nzchar(Sys.getenv("S9_CACHE"))) { saveRDS(a, Sys.getenv("S9_CACHE")); if (nzchar(Sys.getenv("S9_STOP"))) quit(save = "no") }   # debugging aid only
