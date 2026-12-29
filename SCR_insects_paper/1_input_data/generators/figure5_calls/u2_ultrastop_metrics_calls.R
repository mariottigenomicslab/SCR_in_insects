#!/usr/bin/env Rscript
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage7_call_confidence/u2_ultrastop_metrics_calls.R; changed: file paths. Run by run.sh (from <out>/work).
# =============================================================================
# Ultrastop single-sample SCR metrics and calls (EXPLORATORY; category 3, experimental). Step 2 of 3.
# Reuses: V06 C21 tables (FPKM_not_log_ribo_plastid.tsv, with_filtering.tsv, in/ count matrices), the stored GAM band
# (fig5_objects_for_supplementary.rds $band; the four GAMs are re-instantiated from it with the published code, NOT refitted on
# any new data), ultrastop raw counts/coverage from u1 (C03a unique-read arrays). Changes no existing table, call or threshold.
# Run from the project root: R_LIBS_USER=environments/R-lib/4.5 Rscript --vanilla scripts/u2_ultrastop_metrics_calls.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(mgcv) })
OUT <- "chain/fig5_stage7_call_confidence/ultrastop"; TAB <- file.path(OUT, "tables"); WK <- file.path(OUT, "work")
V <- "inputs"; C21 <- file.path(V, "compute/c21_fig5")
o <- readRDS("chain/first_pass/fig5_objects_for_supplementary.rds"); band <- as.data.table(o$band)
gam_fit <- list(RT_min = gam(RT_min ~ s(expr_mid, k = 6), data = band), RT_max = gam(RT_max ~ s(expr_mid, k = 6), data = band),
                pmin = gam(percetage_min ~ s(expr_mid, k = 6), data = band), dmax = gam(dropoff_max ~ s(expr_mid, k = 6), data = band))
thr <- function(x) data.table(RT_min_learned = as.numeric(predict(gam_fit$RT_min, list(expr_mid = x))), RT_max_learned = as.numeric(predict(gam_fit$RT_max, list(expr_mid = x))),
                              percetagemin_learned = as.numeric(predict(gam_fit$pmin, list(expr_mid = x))), RT_dropoff_max = as.numeric(predict(gam_fit$dmax, list(expr_mid = x))))
call_rule <- function(d) with(d, (RT_rate >= RT_min_learned) & (RT_rate <= RT_max_learned) & (percentage_of_non_zero_bp >= percetagemin_learned) &
  (drop_off <= RT_dropoff_max) & (expression >= 0.1) & (first_quartile_of_the_length >= index_of_first_nonzero) & (index_of_last_nonzero >= last_quartile_of_the_length))

# ---- (A) validation 1: re-instantiated GAMs reproduce the stored thresholds and calls of the 928-gene heatmap set ----
dc <- as.data.table(o$df_calls)
chk <- cbind(dc[, .(RT_min_learned, RT_max_learned, percetagemin_learned, RT_dropoff_max)], thr(dc$expression))
v1 <- data.table(check = "max |stored - re-instantiated GAM| over 62,176 rows", RT_min = max(abs(chk[[1]] - chk[[5]])), RT_max = max(abs(chk[[2]] - chk[[6]])),
                 pct_min = max(abs(chk[[3]] - chk[[7]])), dropoff_max = max(abs(chk[[4]] - chk[[8]])))
d2 <- copy(dc); d2[, c("RT_min_learned", "RT_max_learned", "percetagemin_learned", "RT_dropoff_max") := thr(expression)]
v1[, calls_identical := all(call_rule(d2) == dc$is_readthrough_in_sample, na.rm = TRUE)]
fwrite(v1, file.path(TAB, "V1_validation_gam_reinstantiation.tsv"), sep = "\t")

# ---- (B) effective library size per library, from the existing FPKM values and raw counts (TMM factor included) ----
meta <- fread(file.path(C21, "in/metadata_table_percentage_mapped_reads.tsv")); libs <- readLines(file.path(WK, "libs67.txt"))
nm <- unique(meta[Library.type == "ribo" & Custom.file.name %in% libs, .(Custom.file.name, name_in_gene_counts)])
cnt <- rbind(fread(file.path(C21, "in/all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv"), drop = c("Chr", "Start", "End", "Strand")),
             { x <- fread(file.path(C21, "in/all_gene_counts_CDS_feature_counts_114nt_correct_with_selenoproteins.tsv"), drop = c("Chr", "Start", "End", "Strand")); x[, cds_id := paste0(cds_id, "_114nt")]; x })
cl <- melt(cnt, id.vars = c("cds_id", "length"), variable.name = "name_in_gene_counts", value.name = "count")
cl[, Custom.file.name := sub("\\.gene\\.counts\\.CDS$", "", as.character(name_in_gene_counts))]; cl[, name_in_gene_counts := NULL]; cl <- cl[Custom.file.name %in% libs]   # matrix headers = <library>.gene.counts.CDS
wf <- fread(file.path(C21, "slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv"),
            select = c("cds_id", "expression", "Custom.file.name", "orf"))
wf <- wf[Custom.file.name %in% libs, .(cds_id, Custom.file.name, expression, orf)]
cl <- merge(cl, wf, by = c("cds_id", "Custom.file.name"))
cl[, Leff := ifelse(count > 0 & expression > 0, count * 1e9 / (length * expression), NA_real_)]
Ls <- cl[, .(Leff = median(Leff, na.rm = TRUE), cv = sd(Leff, na.rm = TRUE) / mean(Leff, na.rm = TRUE), n_rows = sum(!is.na(Leff))), by = .(Custom.file.name)]
Lreg <- cl[, .(Leff = median(Leff, na.rm = TRUE)), by = .(Custom.file.name, orf)][, dcast(.SD, Custom.file.name ~ orf, value.var = "Leff")]
Ls <- merge(Ls, Lreg, by = "Custom.file.name"); Ls[, region_ratio_max := pmax(main_orf, second_orf, `114nt`) / pmin(main_orf, second_orf, `114nt`)]
fwrite(Ls, file.path(TAB, "V2_effective_library_size_calibration.tsv"), sep = "\t")
cat("Leff CV across rows: max", round(max(Ls$cv), 6), "| region ratio max", round(max(Ls$region_ratio_max), 6), "| libs", nrow(Ls), "\n")
Leff <- setNames(Ls$Leff, Ls$Custom.file.name)

# ---- (C) validation 2: recompute RT_rate, drop_off, expression for existing genes from counts + Leff vs the published table ----
tab <- fread(file.path(C21, "FPKM_not_log_ribo_plastid.tsv"), select = c("Custom.file.name", "cds_id", "transcript_id", "gene_ID", "expression", "length", "RT_rate", "drop_off",
             "percentage_of_non_zero_bp", "index_of_first_nonzero", "first_quartile_of_the_length", "index_of_last_nonzero", "last_quartile_of_the_length", "total_orf_length"))
cm <- dcast(cl[, .(tx = sub("_(main_orf|second_orf|114nt)$", "", cds_id), Custom.file.name, orf, count, length)], tx + Custom.file.name ~ orf, value.var = c("count", "length"))
cm[, `:=`(L = Leff[Custom.file.name])]
cm[, `:=`(f_main = count_main_orf * 1e9 / (length_main_orf * L), f_ext = count_second_orf * 1e9 / (length_second_orf * L), f_114 = `count_114nt` * 1e9 / (`length_114nt` * L))]
cm[, `:=`(RT_rate = f_ext / (f_main + 0.01), drop_off = f_114 / (f_ext + 0.01))]
vv <- merge(tab[, .(tx = transcript_id, Custom.file.name, expression, RT_rate_pub = RT_rate, drop_off_pub = drop_off)], cm, by = c("tx", "Custom.file.name"), suffixes = c("", "_re"))
v2 <- vv[, .(rows = .N, expression_max_rel_err = max(abs(f_ext - expression) / pmax(expression, 1e-9)), RT_rate_max_abs_err = max(abs(RT_rate - RT_rate_pub)),
             drop_off_max_abs_err = max(abs(drop_off - drop_off_pub)), RT_rate_rel_err_q99 = quantile(abs(RT_rate - RT_rate_pub) / pmax(RT_rate_pub, 1e-9), .99))]
fwrite(v2, file.path(TAB, "V3_validation_metric_recompute_from_counts.tsv"), sep = "\t"); print(v2)

# ---- (D) ultrastop: metrics, thresholds, calls ----
tg <- fread(file.path(V, "tables/c05_ml/training_genes.tsv")); us_genes <- tg[class == "NO", gene_ID]
ft <- fread(file.path(V, "tables/c05_ml/feature_table.tsv"), select = c("transcript_id", "gene_ID"))
us_tx <- ft[gene_ID %in% us_genes, .(transcript_id, gene_ID)]; stopifnot(uniqueN(us_tx$gene_ID) == 377, nrow(us_tx) == 377)
u <- fread(file.path(WK, "ultrastop_counts_cov.tsv.gz")); u <- merge(u, us_tx, by = "transcript_id")
stopifnot(uniqueN(u$transcript_id) == 377, uniqueN(u$Custom.file.name) == 67)
u[, L := Leff[Custom.file.name]]
u[, `:=`(f_main = n_main * 1e9 / (len_main * L), expression = n_second * 1e9 / (len_second * L), f_down = n_down * 1e9 / (len_down * L))]
u[, `:=`(RT_rate = expression / (f_main + 0.01), drop_off = f_down / (expression + 0.01))]
u <- cbind(u, thr(u$expression)); u[, `:=`(percentage_of_non_zero_bp = as.numeric(percentage_of_non_zero_bp))]
for (v in c("index_of_first_nonzero", "index_of_last_nonzero")) set(u, j = v, value = suppressWarnings(as.numeric(u[[v]])))
u[, crit_rate := RT_rate >= RT_min_learned & RT_rate <= RT_max_learned]; u[, crit_cov := percentage_of_non_zero_bp >= percetagemin_learned]
u[, crit_drop := drop_off <= RT_dropoff_max]; u[, crit_expr := expression >= 0.1]
u[, crit_quart := first_quartile_of_the_length >= index_of_first_nonzero & index_of_last_nonzero >= last_quartile_of_the_length]
u[, is_readthrough_in_sample := call_rule(u)]; u[is.na(is_readthrough_in_sample), is_readthrough_in_sample := FALSE]
u[, S := is_readthrough_in_sample & f_main >= 10]          # matrix state 10: call AND CDS FPKM >= 10
u[, first_pos_rel := index_of_first_nonzero / len_second]; u[, last_pos_rel := index_of_last_nonzero / len_second]
u[, cds_fpkm := f_main]; u[, ext_fpkm := expression]; u[, n_ext := n_second]
fwrite(u, file.path(TAB, "ultrastop_per_library_metrics.tsv.gz"), sep = "\t")

# C21 gates applied to ultrastop transcripts (why they would have been excluded even if present in the matrix)
g <- u[, .(len_second = len_second[1], len_down = len_down[1], any_ext_read = any(n_second > 0), any_main = any(n_main > 0), n_libs_ext_read = sum(n_second > 0), n_calls = sum(is_readthrough_in_sample)), by = .(transcript_id, gene_ID)]
gate <- data.table(gate = c("ultrastop reference genes (V06 training negatives)", "extension > 15 nt (C21 keep_2 length gate)", "AND >= 1 read in extension in >= 1 of 67 libs (keep_2)", "AND main ORF not all zero",
                            "ext <= 15 nt", "ext 16-30 nt", "ext 31-60 nt", "ext > 60 nt"),
                   genes = c(nrow(g), g[len_second > 15, .N], g[len_second > 15 & any_ext_read, .N], g[len_second > 15 & any_ext_read & any_main, .N], g[len_second <= 15, .N],
                             g[len_second > 15 & len_second <= 30, .N], g[len_second > 30 & len_second <= 60, .N], g[len_second > 60, .N]))
fwrite(gate, file.path(TAB, "T1_c21_gate_attrition_ultrastop.tsv"), sep = "\t"); fwrite(g, file.path(TAB, "ultrastop_gene_summary_raw.tsv"), sep = "\t"); print(gate)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_u2.txt"))
cat("ultrastop gene-library rows:", nrow(u), "| calls:", u[, sum(is_readthrough_in_sample)], "| S (call & CDS FPKM>=10):", u[, sum(S)], "\n")
