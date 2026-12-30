#!/usr/bin/env bash
# =============================================================================
# Rebuild one group of the computed inputs that the release ships as data, and compare it with the shipped files.
# Not needed to reproduce the paper (the shipped data are used by default); see README.md in this folder.
#
# Usage (from SCR_insects_paper/):  bash 1_input_data/generators/make_computed_inputs.sh <group> <new_output_folder>
#   group  score_components | cv_folds_reference | with_GSE99920 | riboseq_unique_counts
#          (fig1F_metagene_aggregate and fig4_proteomics_cache: see README.md, not automated here)
# The output folder must not exist (nothing is overwritten). At the end every rebuilt file is compared byte-for-byte
# with 1_input_data/computed_unpacked/<group>/ and the result is printed (and written to <out>/COMPARISON.tsv).
# =============================================================================
set -euo pipefail
[ $# -eq 2 ] || { sed -n 5,10p "$0"; exit 1; }
GROUP=$1; cd "$(dirname "$0")/../.."
. config/paths.sh
OUT=$(mkdir -p "$(dirname "$2")" && cd "$(dirname "$2")" && pwd)/$(basename "$2")
[ -e "$OUT" ] && { echo "STOP: $OUT exists (nothing is overwritten)"; exit 1; }
mkdir -p "$OUT"; REL=$(pwd); GEN=$REL/1_input_data/generators; SHIP=$REL/$CI/$GROUP
WPA=$(cd "$WP" && pwd)
export R_LIBS_USER=${R_LIBS_USER:-$WPA/environments/R-lib/4.5}
RS="Rscript --vanilla"
step() { echo "[$(date +%T)] $*"; }

# compare <rebuilt file> <shipped file relative to the group>
compare() { local r
  if [ ! -e "$1" ]; then r="MISSING in rebuild"
  elif cmp -s "$1" "$SHIP/$2"; then r=IDENTICAL
  elif [[ "$1" == *.gz ]] && cmp -s <(zcat "$1") <(zcat "$SHIP/$2"); then r="IDENTICAL (uncompressed)"
  else r=DIFFERENT; fi
  printf "%s\t%s\n" "$2" "$r" | tee -a "$OUT/COMPARISON.tsv"; }

case $GROUP in
score_components)
  # C04 stop -> sense variants (from the authors' VCF of the stop codons), C09 codon usage (GC3, CAI), C18 screen hits.
  # The scripts read their inputs through the original analysis folder's config/paths.R (author data), so they run from there.
  step "C04, C09, C18 (seconds)"
  ( cd "$WPA" && SCR_ROOT="$WPA" GEN_OUT="$OUT/c04" $RS "$GEN/score_components/c04_stop_variants.R" ) > "$OUT/c04.log" 2>&1
  ( cd "$WPA" && SCR_ROOT="$WPA" SCR_C09_OUT="$OUT/c09" $RS "$GEN/score_components/c09_codon_usage.R" ) > "$OUT/c09.log" 2>&1
  ( cd "$WPA" && SCR_ROOT="$WPA" SCREEN_T9="${SCREEN_T9:-$GEN/../../results/5_experiments/data/T9_screen.tsv.gz}" GEN_OUT="$OUT/c18" $RS "$GEN/score_components/c18_screening_hits.R" ) > "$OUT/c18.log" 2>&1
  compare "$OUT/c04/stop_to_sense_genes.tsv"            stop_to_sense_genes.tsv
  compare "$OUT/c09/info_about_metrics_codon_usage.tsv" info_about_metrics_codon_usage.tsv
  compare "$OUT/c18/screening_hits_medium_vs_low.tsv"   screening_hits_medium_vs_low.tsv ;;
cv_folds_reference)
  # Folds from the model inputs they were made from (original analysis folder; corrected processing, all alignments).
  step "reference folds (seconds)"
  $RS "$GEN/cv_folds_reference/make_reference_folds.R" "$WPA/results/versions/V04_marco/compute/c05_ml" "$OUT/folds.tsv" > "$OUT/folds.log" 2>&1
  compare "$OUT/folds.tsv" folds.tsv ;;
with_GSE99920)
  # The release's own steps 2 and 3 with GSE99920 kept (76 libraries instead of 67). ~25 min on 4 cores.
  step "steps 2-3 with all 76 libraries (~25 min)"
  SCR_EXCLUDED_PROJECT=none SCR_RESULTS="$OUT" bash 2_riboseq_processing/run_step2.sh > "$OUT/step2.log" 2>&1
  SCR_EXCLUDED_PROJECT=none SCR_RESULTS="$OUT" bash 3_readthrough_prediction/run_step3.sh "${CORES:-4}" > "$OUT/step3.log" 2>&1
  S3=$OUT/3_readthrough_prediction
  compare "$S3/cross_validation/heldout_probs.tsv.gz"   heldout_probs_A1w.tsv.gz
  compare "$S3/model_inputs/cv_folds.tsv"               folds.tsv
  compare "$S3/catalogue/scored_candidates_T3.tsv"      scored_candidates_T3.tsv
  for f in $(cd "$SHIP/model_inputs" && ls); do compare "$S3/model_inputs/$f" "model_inputs/$f"; done ;;
riboseq_unique_counts)
  # Reads every Ribo-seq BAM (several hours; needs BAM_ROOT and PLASTID_PY in config/local.env).
  step "BAM passes 2.1-2.3 (hours)"
  SCR_RESULTS="$OUT" bash 2_riboseq_processing/run_step2.sh --from-bams "${CORES:-4}" > "$OUT/step2.log" 2>&1
  B=$OUT/2_riboseq_processing/bam_pass
  ( cd "$SHIP" && find . -type f | sed 's#^\./##' | LC_ALL=C sort ) | while read -r f; do compare "$B/$f" "$f"; done ;;
*) echo "unknown group: $GROUP (see README.md)"; exit 1 ;;
esac
step "done: $(cut -f2 "$OUT/COMPARISON.tsv" | sort | uniq -c | tr '\n' ' ')"
