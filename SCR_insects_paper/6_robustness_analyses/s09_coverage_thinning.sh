#!/usr/bin/env bash
# =============================================================================
# Supplementary Figure S9 + detection-limit table: reads of well-covered training genes are removed at random (keeping 100 %
# to 1 %) and the thinned copies are classified by models that never saw the gene.
# Usage (from SCR_insects_paper/): bash 6_robustness_analyses/s09_coverage_thinning.sh <out_dir> [cores, default 2]
# Needs steps 2 and 3. Time ~25 min with 2 cores, < 1 GB RAM. Stops if <out_dir> exists.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=${1:?out_dir}; CORES=${2:-2}
. config/paths.sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="$PLASTID_PY -I"; RS="Rscript --vanilla"; D=6_robustness_analyses; S2=$RESULTS/2_riboseq_processing
[ -e "$OUT" ] && { echo "STOP: $OUT already exists (nothing is overwritten)"; exit 1; }
need_python numpy pandas scipy
mkdir -p "$OUT"
step() { echo "[$(date +%T)] $*"; }
step "select well-covered training genes"
$RS $D/s09_coverage_thinning.R select "$OUT"
one_set() {   # thin the counts of one gene set, then compute the same features as step 2
  $PY $D/s09_thin_counts.py --in "$S2/$1" --transcripts "$OUT/transcripts_$1.txt" --factors 1,2,5,10,20,50,100 --reps 3 \
      --seed 20261216 --out "$OUT/c03/$1" &&
  $PY 2_riboseq_processing/4_aggregate_features.py --in "$OUT/c03/$1" --out "$OUT/c03/$1/features.tsv" \
      --sample-scale "$BAM_PASS/unique_library_sizes.tsv" --conserved "$CONSERVED" --tx2gene "$TX2GENE"
}
step "thin counts and compute features (factors 1-100, 3 repeats, 67 libraries)"
if [ "$CORES" -gt 1 ]; then
  one_set all & A=$!; one_set ultrastop & B=$!
  rc=0; wait $A || rc=1; wait $B || rc=1; [ $rc = 0 ] || { echo "FAILED: thinning or features"; exit 1; }
else one_set all; one_set ultrastop; fi
step "refit (5 folds), score the thinned copies, guards"
$RS $D/s09_coverage_thinning.R evaluate "$OUT" "$CORES"
step "figure"
$RS $D/s09_coverage_thinning_page.R "$OUT/detection_limit_summary.tsv" "$OUT/figure"
step "done: $OUT"
