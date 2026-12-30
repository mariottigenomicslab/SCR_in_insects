# =============================================================================
# Where every input file is. This is the ONLY file you need to edit if your data are somewhere else.
# All paths are relative to the folder SCR_insects_paper/ (the scripts are always run from there).
#
# Author inputs (annotation, conservation tables, DeepLoc, ...) are read from 1_input_data/source/, which has the
# same folder layout as the original analysis folder (data/inputs/..., config/...). It comes with the release archive
# (made by 1_input_data/package_author_inputs.sh). The 463 MB fig5_upstream gene-count table is not
# needed: the S10 gene universe taken from it is shipped in 1_input_data/annotation/.
# =============================================================================
WP <- "1_input_data/source"   # mirror of the inputs, layout of the original analysis folder
# computed inputs shipped as data (1_input_data/computed/*.tar.gz), unpacked and checked on first use; to use inputs
# you rebuilt yourself (1_input_data/generators/), point the entries below to them
CI <- "1_input_data/computed_unpacked"
if (!file.exists(file.path(CI, ".unpacked_ok")) && system2("bash", "1_input_data/unpack_computed_inputs.sh") != 0)
  stop("computed inputs not available (see 1_input_data/README.md)")
INPUTS <- list(
  # step 2 output: per-gene Ribo-seq features (corrected processing) for all transcripts and for ultrastop transcripts
  # (placeholders for V05 only; the default V06 analysis sets the four step-2 entries below)
  features_all        = file.path(WP, "results/common/corrected_processing/c03/all/features.tsv"),
  features_ultrastop  = file.path(WP, "results/common/corrected_processing/c03/ultrastop/features.tsv"),
  # annotation tables
  extension_lengths_gtf = file.path(WP, "data/inputs/second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins_with_true_negatives_with_lengths.gtf"),
  genes_stop_in_cds   = file.path(WP, "data/inputs/genes_with_stop_codon_in_CDS_Jungreis2016.tsv"),
  # score components (published 15-point score)
  conservation_main   = file.path(WP, "data/inputs/curated_repo/tables/info_about_positions_main.tsv"),
  conservation_second = file.path(WP, "data/inputs/curated_repo/tables/info_about_positions_second.tsv"),
  stop_spanning_reads = file.path(WP, "results/common/corrected_processing/c08/SCR_supported_reads_all_genes.tsv"),
  second_stop_peak    = file.path(WP, "results/common/corrected_processing/c08/peak_at_second_stop.txt"),
  codon_usage         = file.path(CI, "score_components/info_about_metrics_codon_usage.tsv"),
  stop_to_sense       = file.path(CI, "score_components/stop_to_sense_genes.tsv"),
  screening_hits      = file.path(CI, "score_components/screening_hits_medium_vs_low.tsv"),
  conserved_scr_genes = file.path(WP, "data/inputs/curated_repo/tables/flybase_scr_genes_converted_to_old_version.tsv"),
  transcript_gene     = file.path(WP, "data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv")
)
# ---- which analysis -------------------------------------------------------------------------------------------
# V06 (default) = the final analysis of the revised paper: uniquely mapped reads (NH = 1) of the 67 libraries
#   without GSE99920. Its Ribo-seq inputs differ from V05 only in the per-gene features and the
#   stop-codon read tables; the cross-validation reuses the reference fold assignment (the V05 folds) restricted to
#   the labelled genes present (as workflow/scripts/v05_without_Chen.R).
# V05 = the earlier final analysis (all reads, 76 libraries); kept to verify the chain against the original analysis folder.
ANALYSIS <- Sys.getenv("SCR_ANALYSIS", "V06")
stopifnot(ANALYSIS %in% c("V05", "V06"))
if (ANALYSIS == "V05") {   # the V05 step-2 tables are not part of the release; give the folder of a project that has them
  V5 <- Sys.getenv("SCR_V05_ROOT", ""); if (!nzchar(V5)) stop("SCR_ANALYSIS=V05 needs SCR_V05_ROOT (an original analysis folder with results/common/corrected_processing)")
  for (n in c("features_all", "features_ultrastop", "stop_spanning_reads", "second_stop_peak"))
    INPUTS[[n]] <- sub(paste0("^", WP), V5, INPUTS[[n]])
}
if (ANALYSIS == "V06") {
  # Step-2 outputs: from this release's step 2 when it has been run (results/2_riboseq_processing; verified identical,
  # ../verification/verification_step2_V06.tsv), otherwise from the shipped copy in 1_input_data/source (identical).
  S2 <- file.path(Sys.getenv("SCR_RESULTS", "results"), "2_riboseq_processing")
  if (dir.exists(S2) && !file.exists(file.path(S2, "c08", "SCR_supported_reads_all_genes.tsv")))
    stop("step 2 was started but not finished in ", S2, ": rename or remove that folder, then run step 2 again")
  if (file.exists(file.path(S2, "c08", "SCR_supported_reads_all_genes.tsv"))) {
    INPUTS$features_all <- file.path(S2, "all/features.tsv"); INPUTS$features_ultrastop <- file.path(S2, "ultrastop/features.tsv")
    INPUTS$stop_spanning_reads <- file.path(S2, "c08/SCR_supported_reads_all_genes.tsv")
    INPUTS$second_stop_peak <- file.path(S2, "c08/peak_at_second_stop.txt")
  } else {
    message("step 2 has not been run here: using its shipped outputs (1_input_data/source)")
    V6 <- file.path(WP, "results/versions/V06_unique_without_Chen/compute")
    INPUTS$features_all        <- file.path(V6, "c03/all/features.tsv")
    INPUTS$features_ultrastop  <- file.path(V6, "c03/ultrastop/features.tsv")
    INPUTS$stop_spanning_reads <- file.path(V6, "c08/SCR_supported_reads_all_genes.tsv")
    INPUTS$second_stop_peak    <- file.path(V6, "c08/peak_at_second_stop.txt")
  }
  INPUTS$reference_folds     <- file.path(CI, "cv_folds_reference/folds.tsv")   # = V05 cv_folds.tsv
}
missing <- names(INPUTS)[!file.exists(unlist(INPUTS))]
if (length(missing)) stop("Input file(s) not found: ", paste(missing, collapse = ", "), " - check config/paths.R")
RESULTS <- Sys.getenv("SCR_RESULTS", "results")   # all outputs go below this folder
# files made by step 3.0 and read by the later step-3 scripts
MODEL_INPUTS <- file.path(RESULTS, "3_readthrough_prediction", "model_inputs")
INPUTS$ml_matrix <- file.path(MODEL_INPUTS, "ml_matrix.rds"); INPUTS$feature_table <- file.path(MODEL_INPUTS, "feature_table.tsv")
INPUTS$gene_sets <- file.path(MODEL_INPUTS, "gene_sets.tsv"); INPUTS$extension_lengths <- file.path(MODEL_INPUTS, "extension_lengths.tsv")
INPUTS$cv_folds  <- file.path(MODEL_INPUTS, "cv_folds.tsv")
# ---- supplementary tables (step 8) -----------------------------------------------------------------------------
EXCLUDED_DATASETS <- "Chen2017"   # GSE99920 (RNase T1), excluded from the final analysis (T1 lists the datasets used)
TABLE_INPUTS <- list(
  metadata = "1_input_data/metadata",                                   # static tables (T1 columns, T8, T10-T12)
  screen = file.path(RESULTS, "5_experiments/data"),                    # T7, T9 (step 5)
  flybase_genes = "1_input_data/annotation/flybase_r5.57_genes.tsv",
  flybase_transcripts = "1_input_data/annotation/flybase_r5.57_transcripts.tsv",
  deeploc_canonical = file.path(WP, "data/inputs/suppl_figs/deeploc_main_results_20260408-200741.csv"),
  deeploc_extended = file.path(WP, "data/inputs/suppl_figs/deeploc_main_second_selected_all_chunks_version2.csv"),
  # T6 = localisation changes, made with Suppl. Fig. S18 in step 7 of this release
  localisation_changes = file.path(RESULTS, "7_figures/supplementary/S32/S32_changed_localizations.tsv"),
  # T2 second block (step 6): the same pipeline with the GSE99920 libraries included
  compare_with_GSE99920 = list(`Same pipeline, GSE99920 included (76 libraries)` = c(
    file.path(CI, "with_GSE99920/heldout_probs_A1w.tsv.gz"),
    file.path(CI, "with_GSE99920/folds.tsv"))))
