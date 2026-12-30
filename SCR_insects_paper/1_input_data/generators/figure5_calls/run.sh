#!/usr/bin/env bash
# =============================================================================
# Per-sample SCR calls of Figure 5 (which gene shows readthrough in which Ribo-seq library), from data shipped in the release to the
# files of 1_input_data/computed/figure5_calls.tar.gz. Not needed to reproduce the paper (the shipped files are used by default).
#
# Usage (from SCR_insects_paper/):  bash 1_input_data/generators/figure5_calls/run.sh <new_output_folder>
# Needs   step 3 (results/3_readthrough_prediction; other results folder: SCR_RESULTS=...), the unpacked computed inputs,
#         Python with numpy (PLASTID_PY in config/local.env). No BAM files.
# Output  <out>/figure5_calls/  the 11 rebuilt files;  <out>/COMPARISON.tsv  comparison with the shipped files;
#         <out>/work/  intermediate tables (chain/) and links to the inputs (inputs/);  <out>/logs/
# Cores   CORES=n limits the run to n cores (default 2). The model fit always asks for 4 threads, as in the original run.
# The steps keep the stage numbers of the original analysis folder (workflow/analysis/fig5_scr_calls); see README.md in this folder.
# =============================================================================
set -euo pipefail
[ $# -eq 1 ] || { sed -n 6,13p "$0"; exit 1; }
cd "$(dirname "$0")/../../.."; REL=$(pwd); GEN=$REL/1_input_data/generators/figure5_calls
. config/paths.sh
OUT=$(mkdir -p "$(dirname "$1")" && cd "$(dirname "$1")" && pwd)/$(basename "$1")
[ -e "$OUT" ] && { echo "STOP: $OUT exists (nothing is overwritten)"; exit 1; }
STEP3=${STEP3:-$RESULTS/3_readthrough_prediction}; T3=$STEP3/catalogue/scored_candidates_T3.tsv
for f in "$T3" "$STEP3/candidates/predictions.tsv" "$STEP3/final_model/training_genes.tsv" "$STEP3/model_inputs/feature_table.tsv"; do
  [ -s "$f" ] || { echo "STOP: missing $f (run step 3 first)"; exit 1; }; done
need_python numpy
WPA=$(cd "$WP" && pwd); CIA=$(cd "$CI" && pwd); IN5=$CIA/figure5_inputs; SHIP=$CIA/figure5_calls; PY=$(command -v "$PLASTID_PY")
export R_LIBS_USER=${R_LIBS_USER:-$(cd "$WPA" && pwd)/environments/R-lib/4.5} PYTHONDONTWRITEBYTECODE=1
CORES=${CORES:-2}
ALLOWED=$(taskset -cp $$ | sed 's/.*: //' | tr ',' '\n' | awk -F- '{for (i = $1; i <= ($2 == "" ? $1 : $2); i++) print i}' | tail -n "$CORES" | paste -sd,)
taskset -cp "$ALLOWED" $$ > /dev/null
RS="Rscript --vanilla"; LOG=$OUT/logs; mkdir -p "$LOG" "$OUT/work"; cd "$OUT/work"
step() { echo "[$(date +%T)] $*"; }
run() { local l=$1; shift; "$@" > "$LOG/$l.log" 2>&1 || { echo "FAILED: $l (see $LOG/$l.log)"; tail -5 "$LOG/$l.log"; exit 1; }; }

# ---- inputs (links; folder names as in the original analysis folder) ----
FW=inputs/figures/fig5_work_k7s4_SELML_sepnorm_annot; C21=inputs/compute/c21_fig5; S6=chain/fig5_stage6_tier_filter; S7=chain/fig5_stage7_call_confidence/ultrastop
mkdir -p $C21/in inputs/tables/{c05_ml,c06_scoring} $FW/{ref,upstream} chain/{first_pass,s9tmp} $S6/{tables,work/upstream_full} $S7/{work,tables} two_block/{tables,figures}
for s in 9_background_adjusted_calls 10_BG3_heatmaps 13_final_states 15_length_GAM_uniform_filter 19_background_reliability; do mkdir -p chain/fig5_stage$s/{tables,figures}; done
ln -s "$GEN" scripts; ln -s "$WPA/data/inputs/scr-fig4/input" inputs/scr-fig4_input; ln -s "$CIA/riboseq_unique_counts/c03/ultrastop" inputs/ultrastop_profiles
ln -s "$IN5/up_inputs" $C21/up_inputs
for f in FPKM_not_log_ribo_plastid.tsv slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv; do ln -s "$IN5/up_inputs/$f" $C21/$f; done
for f in all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv metadata_table_percentage_mapped_reads.tsv; do ln -s "$IN5/in/$f" $C21/in/$f; done
ln -s "$WPA/data/inputs/c21_counts/three_sourses_annotation_3UTR_extension.csv" $C21/in/
ln -s "$STEP3/candidates/predictions.tsv" "$STEP3/final_model/training_genes.tsv" "$STEP3/model_inputs/feature_table.tsv" inputs/tables/c05_ml/
ln -s "$T3" inputs/tables/c06_scoring/
cp scripts/lists/{exclude_libs.txt,evidence_extra_gene_ids.txt} $S6/work/; cp scripts/lists/libs67.txt $S7/work/

step "candidate table; read counts behind the extensions"
run candidate_table $RS - "$T3" "$FW/ref/three_models_joint_Jungreis_with_col_names_version5.tsv" <<'EOF1'
a <- commandArgs(TRUE); t3 <- read.delim(a[1], check.names = FALSE, stringsAsFactors = FALSE)   # as step 1 of 7_figures/figure5/run_figure5.sh
write.table(t3[, setdiff(names(t3), c("cds_density", "matched_negatives", "low_reference_support"))], a[2], sep = "\t", quote = FALSE, row.names = FALSE)
EOF1
run downstream_counts "$PY" -I scripts/downstream_counts.py "$CIA/riboseq_unique_counts/c03/all" $C21/in/all_gene_counts_CDS_feature_counts_114nt_correct_with_selenoproteins.tsv
step "first pass: thresholds from conserved genes, calls, gene x library matrix (without / with the 20 extra genes)"
run first_pass $RS scripts/first_pass_calls.R $C21/up_inputs $FW/ref/three_models_joint_Jungreis_with_col_names_version5.tsv "$(cat scripts/lists/exclude_libs.txt)" none chain/first_pass
mv chain/first_pass/c_full_orig928.rds $S6/work/; mv chain/first_pass/matirx_for_heatmap_8_and_more_version2.tsv $FW/upstream/
run first_pass_extra $RS scripts/first_pass_calls.R $C21/up_inputs $FW/ref/three_models_joint_Jungreis_with_col_names_version5.tsv "$(cat scripts/lists/exclude_libs.txt)" scripts/lists/evidence_extra_gene_ids.txt $S6/work/upstream_full
step "stage 6: candidate pool";                                   run stage6_select $RS scripts/stage6_select.R; run stage6_clusters $RS scripts/stage6_clusters.R
step "stage 7: ultrastop genes, effective library sizes";         run stage7_u1 "$PY" -I scripts/u1_extract_ultrastop_counts.py $S7/work/libs67.txt $S7/work/ultrastop_counts_cov.tsv.gz
run stage7_u2 $RS scripts/u2_ultrastop_metrics_calls.R
step "stage 9: reference populations, background models";         run stage9_table env S9_CACHE=chain/s9tmp/a.rds S9_STOP=1 $RS scripts/stage9_background_calls.R
run stage9_models $RS scripts/stage9_bg2_bg3.R
step "stage 10: background model for all candidates";             run stage10 $RS scripts/stage10_bg3_heatmaps.R
step "stage 13: states of the candidate pool";                    run stage13 $RS scripts/stage13_final_states.R
step "stage 15: length-dependent thresholds, final states, genes"; run stage15a $RS scripts/stage15a_gam.R; run stage15b $RS scripts/stage15b_calls.R; run stage15c $RS scripts/stage15c_D_T12.R
run collect_calls $RS scripts/collect_shipped_files.R calls "$OUT/figure5_calls"
step "clusters of Figure 5 from the rebuilt calls (7_figures/figure5/1_clusters_GO.R)"
run clusters $RS "$REL/7_figures/figure5/1_clusters_GO.R" "$OUT/figure5_calls" two_block $C21/up_inputs
step "stage 19: background per cluster";                          run stage19 $RS scripts/stage19.R
run collect_background $RS scripts/collect_shipped_files.R background "$OUT/figure5_calls"

# ---- comparison with the shipped files (.gz uncompressed; .rds by value) ----
step "comparison with 1_input_data/computed_unpacked/figure5_calls"
for f in $(cd "$SHIP" && ls); do n=$OUT/figure5_calls/$f; r=DIFFERENT
  if [ ! -e "$n" ]; then r="NOT REPRODUCED"; elif cmp -s "$n" "$SHIP/$f"; then r=IDENTICAL
  elif [[ $f == *.gz ]] && cmp -s <(zcat "$n") <(zcat "$SHIP/$f"); then r="IDENTICAL (uncompressed)"
  elif [[ $f == *.rds ]] && $RS -e 'a <- commandArgs(TRUE); quit(status = !identical(readRDS(a[1]), readRDS(a[2])))' "$n" "$SHIP/$f"; then r="IDENTICAL (values)"; fi
  printf "%s\t%s\n" "$f" "$r" | tee -a "$OUT/COMPARISON.tsv"; done
step "done: $OUT"
