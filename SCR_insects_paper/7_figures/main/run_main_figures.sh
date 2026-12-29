#!/usr/bin/env bash
# =============================================================================
# Main Figures 1, 2 and 4 of the paper (computational panels), in the published layout.
# (Figure 3 = wet-lab experiments, step 5; Figure 5 = per-sample readthrough landscape: 7_figures/figure5/run_figure5.sh.)
#
# Usage (from the folder SCR_insects_paper/):  bash 7_figures/main/run_main_figures.sh
# Needs   steps 2-4 in results/ (features, catalogue T3, tier precision T5).
# Time    ~8 min.  Results: results/7_figures/main/ (nothing is overwritten: stops if the folder exists)
#   Figure1.pdf, Figure2.pdf, Figure4.pdf (+ .png previews)
#   individual_panels/Figure{1,2,4}/   every panel as PDF + the plotted numbers (*.tsv) + panel objects (*.rds)
#
# Panels
#   1B-E  score histogram, model agreement, model support, paired metrics      fig1_BCDE.R
#   1F    Ribo-seq metagene around the stop codons (uniquely mapped reads)       fig1F_metagene.R
#   2     sequence signatures of readthrough (stop context, conservation, ...)   fig2_panels.R
#   4     proteomics evidence for readthrough extensions                         fig4_panels.R
#   assembly into the published page layout                                     fig{1,2,4}_reference_layout.R
# Panels drawn by hand in the published figures (schemes, Fig. 1A) are taken from the authors' figure files.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
. config/paths.sh
export SCR_WP="$WP"
RS="Rscript --vanilla"; M=7_figures/main
O=$RESULTS/7_figures/main; IP=$O/individual_panels; L=$RESULTS/logs
[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
mkdir -p "$IP"/Figure1 "$IP"/Figure2 "$IP"/Figure4 "$L"
step() { echo "[$(date +%T)] $*"; }
run()  { local log=$1; shift; "$@" >> "$L/7_$log.log" 2>&1 || { step "FAILED: see $L/7_$log.log"; exit 1; }; }

# The figure scripts expect one folder with c05_ml/ and c06_scoring/ (the working project's layout): link the
# release outputs into it (links only, nothing is copied or changed).
R=$O/run_inputs; mkdir -p "$R/c05_ml" "$R/c06_scoring"
ln -s "$RESULTS/3_readthrough_prediction/model_inputs/feature_table.tsv"      "$R/c05_ml/feature_table.tsv"
ln -s "$RESULTS/3_readthrough_prediction/model_inputs/extension_lengths.tsv"  "$R/c05_ml/extension_lengths.tsv"
ln -s "$RESULTS/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv"  "$R/c06_scoring/scored_candidates_T3.tsv"
ln -s "$RESULTS/4_readthrough_score/tier_precision_T5.tsv"                   "$R/c06_scoring/tier_precision_T5.tsv"
ULTRA=$RESULTS/2_riboseq_processing/ultrastop/features.tsv
for f in "$R"/c05_ml/* "$R"/c06_scoring/* "$ULTRA" "$METAGENE_AGG/group_sizes.tsv" "$FIG4_PEPTIDE_CACHE"; do
  [ -s "$f" ] || { echo "STOP: missing input $f (run steps 2-4 first; see config/paths.sh)"; exit 1; }; done
export FIG4_PEPTIDE_CACHE FIG_REVISION_FIXES

step "Figure 1: panels B-E"; run fig1 $RS $M/fig1_BCDE.R "$R" "$ULTRA" "$IP/Figure1"
step "Figure 1: panel F (metagene)"; run fig1 $RS $M/fig1F_metagene.R "$METAGENE_AGG" "$IP/Figure1/fig1F"
step "Figure 2: panels"; run fig2 $RS $M/fig2_panels.R "$R" "$IP/Figure2" "$ULTRA"
run fig2 $RS $M/export_panels.R "$IP/Figure2/fig2_panels.rds" "$IP/Figure2" fig2
step "Figure 4: panels"; run fig4 $RS $M/fig4_panels.R "$R" "$IP/Figure4"
rm -f "$IP/Figure4/fig4_final_data.rds"          # 60 MB copy of the proteomics cache, not needed
run fig4 $RS $M/export_panels.R "$IP/Figure4/fig4_panels.rds" "$IP/Figure4" fig4
step "assembly in the published layout"
run fig1 $RS $M/fig1_reference_layout.R "$IP/Figure1" "$O/Figure1.pdf" "$IP/Figure1/fig1F"
run fig2 $RS $M/fig2_reference_layout.R "$IP/Figure2" "$O/Figure2.pdf"
run fig4 $RS $M/fig4_reference_layout.R "$IP/Figure4" "$O/Figure4.pdf"
for f in 1 2 4; do pdftoppm -r 150 -png -singlefile "$O/Figure$f.pdf" "$O/Figure$f"; done
finish_step 7_main_figures
step "main figures done -> $O"
