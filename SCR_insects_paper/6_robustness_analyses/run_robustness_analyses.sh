#!/usr/bin/env bash
# =============================================================================
# Step 6 - robustness analyses of the paper and their figures (Supplementary Figures S10, S06, S03;
# S05/S07 from the per-library profiles).
#
# Usage (from the folder SCR_insects_paper/):  bash 6_robustness_analyses/run_robustness_analyses.sh
# Needs   step 3 in results/ (catalogue, model inputs, cross-validation). Time ~30 min (S9: ~25 min).
# Results results/6_robustness_analyses/ (nothing is overwritten: stops if the folder exists)
#   score_component_dependence/   S10 numbers: correlation between the 15 score components, leave-one-out
#   training_class_coverage/      S06 numbers: CDS and extension coverage of the two training classes + tests
#   with_vs_without_GSE99920/     S03 numbers: inputs/ (features, held-out accuracy) and figure/ (panels A-E)
#   figures/                      the figures in publication layout (PDF + PNG)
#
# Analyses
#   S10  how dependent are the score components, and how much does the ranking rely on any one?
#   S06  is the negative training class (ultrastop genes) confounded with expression?
#   S03   how much do the predictions change when GSE99920 is included? The comparison run
#         ("with GSE99920") is the same pipeline (uniquely mapped reads, same folds) on all 76 libraries; it is read from
#         the original analysis folder (WITH_* below), as for the second block of Supplementary Table T2 (step 8).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
. config/paths.sh
RS="Rscript --vanilla"; D=6_robustness_analyses
S3=$RESULTS/3_readthrough_prediction; O=$RESULTS/6_robustness_analyses; L=$RESULTS/logs
# the same pipeline WITH the GSE99920 libraries (76 libraries, uniquely mapped reads)
WITH=$CI/with_GSE99920                               # shipped data (config/paths.sh); generator: 1_input_data/generators/
WITH_MODEL_INPUTS=$WITH/model_inputs
WITH_HELDOUT=$WITH/heldout_probs_A1w.tsv.gz
WITH_FOLDS=$WITH/folds.tsv
WITH_T3=$WITH/scored_candidates_T3.tsv

[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
for f in "$S3/catalogue/scored_candidates_T3.tsv" "$S3/model_inputs/feature_table.tsv" "$S3/final_model/training_genes.tsv" \
         "$S3/cross_validation/heldout_probs.tsv.gz" "$WITH_HELDOUT" "$WITH_FOLDS" "$WITH_T3"; do
  [ -f "$f" ] || { echo "STOP: input not found: $f"; exit 1; }; done
need_python numpy pandas scipy
mkdir -p "$O" "$L"
step() { echo "[$(date +%T)] $*"; }
run()  { local log=$1; shift; "$@" >> "$L/6_$log.log" 2>&1 || { step "FAILED: see $L/6_$log.log"; exit 1; }; }

step "S10: score component dependence + leave-one-out"
run score_components $RS $D/1_score_component_dependence.R "$S3/catalogue/scored_candidates_T3.tsv" "$O/score_component_dependence"
step "S06: coverage of the training classes"
run training_classes $RS $D/2_training_class_coverage.R - "$S3/model_inputs/feature_table.tsv" "$S3/final_model/training_genes.tsv" \
  "$O/training_class_coverage" "final analysis" "$S3/model_inputs/gene_sets.tsv"
step "S05/S07: metagene of the gene groups and of the training genes"
META="$PLASTID_PY -I $D/2b_training_class_metagene.py --quant $PROFILES/windows --scored $S3/catalogue/scored_candidates_T3.tsv
  --feature-table $S3/model_inputs/feature_table.tsv --training $S3/final_model/training_genes.tsv --ultrastop $RESULTS/2_riboseq_processing/ultrastop/features.tsv"
mkdir -p "$O/training_class_coverage" "$O/training_class_metagene_weighted"
run training_metagene $META --out "$O/training_class_coverage/figure_data_S05_metagene.tsv"
run training_metagene $META --match gene --gene-table "$TX2GENE" --training-only --weights "$FIG5_IN/expression_weights.tsv" \
  --out "$O/training_class_metagene_weighted/figure_data_S07_metagene_weighted.tsv"
step "S03: with vs without GSE99920 (classifier features, held-out accuracy, catalogue comparison)"
run gse99920_inputs $RS $D/3_with_vs_without_GSE99920_inputs.R "$O/with_vs_without_GSE99920/inputs" \
  "$WITH_MODEL_INPUTS" "$WITH_HELDOUT" "$WITH_FOLDS" "$S3/model_inputs" "$S3/cross_validation/heldout_probs.tsv.gz" "$S3/cross_validation/folds.tsv"
run gse99920_compare $RS $D/4_with_vs_without_GSE99920.R "$WITH_T3" "$S3/catalogue/scored_candidates_T3.tsv" \
  "$O/with_vs_without_GSE99920/inputs/classifier_features_with.tsv" "$O/with_vs_without_GSE99920/inputs/classifier_features_without.tsv" \
  "$O/with_vs_without_GSE99920/figure"
step "figures (publication layout)"
run figures $RS $D/5_robustness_figures.R "$O" "$O/figures" "final analysis"
step "S9: read thinning of well-covered genes (~25 min, 2 cores)"
run coverage_thinning bash $D/s09_coverage_thinning.sh "$O/coverage_thinning" 2
finish_step 6_robustness_analyses
step "done: $O/figures"
