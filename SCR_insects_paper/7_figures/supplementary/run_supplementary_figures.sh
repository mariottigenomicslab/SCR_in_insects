#!/usr/bin/env bash
# =============================================================================
# Supplementary figures that depend only on the readthrough catalogue (steps 3-4) and fixed annotation tables.
#
# Usage (from the folder SCR_insects_paper/):  bash 7_figures/supplementary/run_supplementary_figures.sh
# Needs   steps 2-4 in results/ and, for S46, the Figure 4 panels of step 7 (main/run_main_figures.sh).
# Time    ~10 min (S23 GO enrichment is the slowest).
# Results results/7_figures/supplementary/<figure>/  (PDF + PNG preview + the plotted numbers as TSV);
#         SUMMARY.tsv = figure / status / seconds. Nothing is overwritten: stops if the folder exists.
#
# Figures in this part
#   S17      feature values by model support                     s17_features_by_model_support_page.R
#   S04A     feature importance of the final models              s04_feature_importance_page.R
#   S08      overlap with published readthrough gene sets        s08_venn_page.R
#   S18      scoring metrics                                     s18_scoring_metrics_page.R
#   S19/S20  feature distributions (ultrastop control)           s19_s20_feature_distributions_page.R
#   S21      feature gradient across tiers                       s21_tier_gradient_page.R
#   S23      GO enrichment of tier 1-2 genes                     s23_go_enrichment_page.R
#   S30      extended stop-codon context                         s30_stop_context_extended_page.R
#   S31      PhyloCSF of the extensions (>= 30 codons)           s31_phylocsf_page.R
#   S32      predicted localisation changes (DeepLoc)            s32_deeploc_page.R
#   S46      extension length vs proteomics evidence             s46_extension_length_page.R
#   S29      Figure 2 without score components     s29_rescore_..., s29_score_without_components_page.R
# Settings fixed by decisions of the authors (do not change): S17 raw CDS Gini; S08 C-D Fisher universe = catalogue-eligible genes; S19-S21 ultrastop control = genes
# with non-zero Ribo-seq signal (v1 rule); S31 extensions of at least 30 codons.
# Figures built from per-gene Ribo-seq / RNA-seq profiles are in run_supplementary_profiles.sh; the wet-lab figures in step 5.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
. config/paths.sh
export SCR_WP="$WP"
RS="Rscript --vanilla"; S=7_figures/supplementary
O=$RESULTS/7_figures/supplementary; L=$RESULTS/logs; TAG=paper
[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
mkdir -p "$O" "$L"; LOG=$L/7_supplementary_figures.log; SUM=$O/SUMMARY.tsv
printf "figure\tstatus\tseconds\n" > "$SUM"

# The figure scripts expect one folder with c05_ml/ and c06_scoring/ (the working project's layout): link the
# release outputs into it (links only, nothing is copied or changed).
R=$O/run_inputs; mkdir -p "$R/c05_ml" "$R/c06_scoring"
P=$RESULTS/3_readthrough_prediction
ln -s "$P/model_inputs/feature_table.tsv"         "$R/c05_ml/feature_table.tsv"
ln -s "$P/model_inputs/extension_lengths.tsv"     "$R/c05_ml/extension_lengths.tsv"
ln -s "$P/model_inputs/ml_matrix.rds"            "$R/c05_ml/ml_matrix.rds"
ln -s "$P/candidates/predictions.tsv"             "$R/c05_ml/predictions.tsv"
ln -s "$P/final_model/models.rds"                 "$R/c05_ml/models.rds"
ln -s "$P/catalogue/scored_candidates_T3.tsv"     "$R/c06_scoring/scored_candidates_T3.tsv"
ULTRA=$RESULTS/2_riboseq_processing/ultrastop/features.tsv
FIG4=$RESULTS/7_figures/main/individual_panels/Figure4
for f in "$R"/c05_ml/* "$R"/c06_scoring/* "$ULTRA"; do
  [ -s "$f" ] || { echo "STOP: missing input $f (run steps 2-4 first)"; exit 1; }; done

# fig <ID> <folder> <command...>: runs one figure script, records the status; a failure does not stop the others
fig() {
  local id=$1 dir=$O/$2; shift 2; local t0=$SECONDS st
  echo "+ [$id] ${*//\{OUT\}/$dir}" >> "$LOG"
  if "${@//\{OUT\}/$dir}" >> "$LOG" 2>&1; then st=OK; else st="FAILED (see $LOG)"; fi
  printf "%s\t%s\t%s\n" "$id" "$st" $((SECONDS - t0)) >> "$SUM"; echo "[$(date +%T)] $id: $st"
}
fig S17     S17     $RS $S/s17_features_by_model_support_page.R "$R" {OUT} "$TAG" raw
fig S04A    S04     $RS $S/s04_feature_importance_page.R "$R/c05_ml/models.rds" {OUT} "$TAG" "deploy (100%) models" A
fig S3Bfit  S04B    $RS $S/s04b_imputation_models.R {OUT}/models
fig S04B    S04B    $RS $S/s04_feature_importance_page.R "$O/S04B/models/models.rds" {OUT} "$TAG" "deploy (100%) models, 36 features with imputation indicators" B
fig S04     S04     $RS $S/s04_combined_page.R "$O/S04/S04_importance_sorted.tsv" "$O/S04B/S04B_importance_sorted.tsv" {OUT} "$TAG"
fig S08     S08     env S08_UNIVERSE=catalogue $RS $S/s08_venn_page.R "$R" {OUT} "$TAG"
fig S18     S18     $RS $S/s18_scoring_metrics_page.R "$R" {OUT} "$TAG"
fig S19_S20 S19_S20 env ULTRA_RULE=v1_nonzero $RS $S/s19_s20_feature_distributions_page.R "$R" "$ULTRA" "$O/S04/S04_importance_sorted.tsv" {OUT} "$TAG"
fig S21     S21     env ULTRA_RULE=v1_nonzero $RS $S/s21_tier_gradient_page.R "$R" "$ULTRA" {OUT} "$TAG"
fig S23     S23     $RS $S/s23_go_enrichment_page.R "$R" {OUT} "$TAG"
fig S30     S30     $RS $S/s30_stop_context_extended_page.R "$R" {OUT} "$TAG"
# S30 legend: the reference legend box (layout/S30_reference_legend_crop.pdf, cut from the authors' figure) is pasted onto
# the blank top band; 27.4/889.4 pt = ink extent of the page (accepted render S30_SELML_r12). Needs pdftocairo and inkscape.
fig S30leg  S30     bash $S/paste_reference_legend.sh {OUT}/S30_$TAG.pdf $S/layout/S30_reference_legend_crop.pdf {OUT}/S30_${TAG}_reference_legend_aligned.pdf 27.4 889.4
fig S31     S31     env S31_MIN_CODONS=30 $RS $S/s31_phylocsf_page.R "$R" {OUT} "${TAG}_min30codons"
fig S32     S32     $RS $S/s32_deeploc_page.R "$R" {OUT} "$TAG"
# S29: Figure 2 with tiers from a score that leaves out what the panel shows (re-tier, redraw the Figure 2 panels 4 times, page)
fig S29tiers S29    $RS $S/s29_rescore_without_components.R "$R" {OUT}/run
for v in control noLength noGC3CAI noConservation_sizeMatched; do
  fig "S29_$v" S29  $RS 7_figures/main/fig2_panels.R "$O/S29/run/$v" "{OUT}/run/panels/$v" "$ULTRA"; done
fig S29     S29     $RS $S/s29_score_without_components_page.R {OUT}/run {OUT}
if [ -s "$FIG4/fig4A_spectra_per_gene.tsv" ]; then fig S46 S46 $RS $S/s46_extension_length_page.R "$FIG4" {OUT} "$TAG"
else printf "S46\tSKIPPED (run 7_figures/main/run_main_figures.sh first)\t0\n" >> "$SUM"; fi
echo "[$(date +%T)] supplementary figures done -> $SUM"; cat "$SUM"
finish_step 7_supplementary_figures
