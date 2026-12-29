#!/usr/bin/env bash
# Step 3: readthrough prediction, from per-gene features to the final catalogue (Suppl. Table T3).
# Usage (from the folder SCR_insects_paper/):  bash 3_readthrough_prediction/run_step3.sh [cores]
# Time: ~10 min on 8 cores. Results: results/3_readthrough_prediction/. Nothing is overwritten (each script stops
# if its output folder already holds results; delete or rename that folder to rerun).
set -euo pipefail
cd "$(dirname "$0")/.."
CORES=${1:-4}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
RS="Rscript --vanilla"
. config/results_folder.sh; mkdir -p "$RES/logs"
for s in 0_build_model_inputs 1_cross_validation 2_final_model 3_score_candidates 4_final_catalogue 5_heldout_performance; do
  echo "[$(date +%T)] $s"
  if [ "$s" = 1_cross_validation ]; then $RS 3_readthrough_prediction/$s.R "$CORES"; else $RS 3_readthrough_prediction/$s.R; fi \
    > "$RES/logs/$s.log" 2>&1 || { echo "FAILED: see $RES/logs/$s.log"; exit 1; }
  tail -n 1 "$RES/logs/$s.log"
done
finish_step 3_readthrough_prediction
echo "[$(date +%T)] step 3 done"
