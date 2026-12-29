#!/usr/bin/env bash
# =============================================================================
# Supplementary figures built from per-gene Ribo-seq / RNA-seq profiles or from the Figure 5 run.
# Usage (from SCR_insects_paper/):  bash 7_figures/supplementary/run_supplementary_profiles.sh
# Needs   steps 2-4 and Figure 5 (7_figures/figure5/run_figure5.sh). Time ~10 min.
# Results results/7_figures/supplementary_profiles/<figure>/ (PDF, PNG, plotted numbers); data/ = aggregated profiles;
#         SUMMARY.tsv. Nothing is overwritten.
# Figures (folder names are the paper numbers): S22/S24 metagene by nuclease, S25/S27/S28 region densities, S26 5' UTR
#   profile, S12 expression threshold, S48 SCR rate, S13 expression change, S50 translation efficiency by tier, S2 profiles
#   by read length, S11 call thresholds, S52 cluster stability.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
. config/paths.sh
export SCR_WP="$WP" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
RS="Rscript --vanilla"; PY="$PLASTID_PY -I"; S=7_figures/supplementary; TAG=paper
O=$RESULTS/7_figures/supplementary_profiles; D=$O/data; L=$RESULTS/logs; F5=$RESULTS/7_figures/figure5/work
T3=$RESULTS/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv
FT=$RESULTS/3_readthrough_prediction/model_inputs/feature_table.tsv
ULTRA=$RESULTS/2_riboseq_processing/ultrastop/features.tsv
TE=$RESULTS/7_figures/figure5/two_block/tables/TE_with_SCR.tsv     # two-block Figure 5
T2=$RESULTS/7_figures/figure5/two_block/tables; CALLS=$CI/figure5_calls
TE_META=$FIG5_IN/in/metadata_table_percentage_mapped_reads.tsv
[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
for f in "$T3" "$FT" "$ULTRA" "$TE"; do [ -s "$f" ] || { echo "STOP: missing input $f (run steps 2-4 and Figure 5 first)"; exit 1; }; done
[ -e Rplots.pdf ] || trap 'rm -f Rplots.pdf' EXIT     # R's default device, written by a figure script of this run
need_python numpy pandas scipy
mkdir -p "$D" "$L"; LOG=$L/7_supplementary_profiles.log; SUM=$O/SUMMARY.tsv
printf "figure\tstatus\tseconds\n" > "$SUM"
run() { "$@" >> "$LOG" 2>&1 || { echo "FAILED: see $LOG"; exit 1; }; }
run $PY $S/c10_metagene_groups.py --quant "$PROFILES/windows" --scored "$T3" --feature-table "$FT" --ultrastop "$ULTRA" --out "$D/metagene_by_nuclease.tsv"
run $PY $S/c10_regions_groups.py --quant "$PROFILES/regions" --scored "$T3" --ultrastop "$ULTRA" --gtf "$PROFILES/SEL_ML_5UTR_CDS_3UTR_r5.57.gtf" --out "$D"
run $RS $S/s50_region_te.R "$PROFILES/stop_region" "$TE_META" "$TE" "$D/S50_region_te.tsv"
run $PY $S/c10_regions_groups.py --quant "$S02_PROFILES/regions" --scored "$T3" --ultrastop "$ULTRA" --gtf "$S02_PROFILES/appris_metagene.gtf" --out "$O/data_S02_APPRIS"
fig() {
  local id=$1 dir=$O/$2; shift 2; local t0=$SECONDS st
  echo "+ [$id] ${*//\{OUT\}/$dir}" >> "$LOG"
  if "${@//\{OUT\}/$dir}" >> "$LOG" 2>&1; then st=OK; else st="FAILED (see $LOG)"; fi
  printf "%s\t%s\t%s\n" "$id" "$st" $((SECONDS - t0)) >> "$SUM"; echo "[$(date +%T)] $id: $st"
}
fig S22_S24     S22_S24     $RS $S/s22_s24_metagene_by_nuclease_page.R "$D/metagene_by_nuclease.tsv" {OUT} "$TAG"
fig S25_S27_S28 S25_S27_S28 $RS $S/s25_s27_s28_region_density_pages.R "$D/regions_by_nuclease.tsv" "$T3" "$ULTRA" {OUT} "$TAG"
fig S26         S26         $RS $S/s26_utr5_profile_page.R "$D/metagene_by_nuclease.tsv" {OUT} "$TAG"
fig S12         S12         $RS $S/s12_expression_threshold_page.R "$FIG5_IN/up_inputs" "$F5/ref" 12,9,6 s2_wt_harr30 {OUT}
fig S48         S48         $RS $S/s48_scr_rate_page.R {OUT} "$TAG" "$CALLS" "$T2" "$F5"
fig S13         S13         env S13_MIN_SAMPLES=3 S13_SIG_Y=3.75 $RS $S/s13_expression_change_page.R "$TE" {OUT} "$TAG"
fig S50         S50         $RS $S/s50_te_by_tier_page.R "$TE" {OUT} "$TAG" "$D/S50_region_te.tsv"
fig S02         S02         $RS $S/s02_read_length_profiles_page.R "$O/data_S02_APPRIS/S02_profiles.tsv" {OUT} "$TAG"
fig S11         S11         $RS $S/s11_scr_call_thresholds_page.R {OUT} "$TAG" "$CALLS"
fig S52         S52         $RS $S/s52_cluster_noise_stability_page.R {OUT} "$TAG" "$CALLS" "$T2"
finish_step 7_supplementary_profiles
echo "[$(date +%T)] done -> $SUM"
