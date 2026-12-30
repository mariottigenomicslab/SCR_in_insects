#!/usr/bin/env bash
# =============================================================================
# Regenerate the computational results of the paper, step by step.
# Usage (from this folder):  bash run_all.sh [cores]        (default 4 cores; only step 3 uses more than one)
#   env SCR_RESULTS=<folder>  write to another results folder (default results/)
# Can be run again at any time: a finished step is recognised by its checked outputs (config/expected_outputs.tsv) and
# skipped. A step that was interrupted or failed stops the run with the list of missing files; nothing is deleted.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
CORES=${1:-4}; [[ $CORES =~ ^[1-9][0-9]*$ ]] || { echo "STOP: cores must be a positive number, not '$CORES'" >&2; exit 1; }
[ ! -f config/local.env ] || . config/local.env
# Check all programs now, not after half an hour of work
missing=0
need() { command -v "$1" >/dev/null 2>&1 || { echo "MISSING: $1 ($2)" >&2; missing=1; }; }
need Rscript                 "install R 4.5, https://cran.r-project.org"
need "${PYTHON:-python3}"    "type: conda activate scr"
need "${RNAFOLD:-RNAfold}"   "type: conda activate scr"
need gs                      "Ubuntu package ghostscript"
need pdftk                   "Ubuntu package pdftk"
need inkscape                "Ubuntu package inkscape"
for p in pdftoppm pdftocairo pdfinfo; do need $p "Ubuntu package poppler-utils"; done
[ $missing = 0 ] || { echo "STOP: install the programs listed above (README.md, route B, point B), then start again" >&2; exit 1; }
. config/results_folder.sh
mkdir -p "$RES/logs"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
step4() { local s l
  for s in 1_tier_precision_T5 2_heldout_controls_T5T; do l="$RES/logs/4_${s#*_}.log"
    Rscript --vanilla "4_readthrough_score/$s.R" > "$l" 2>&1 || { echo "FAILED: see $l"; exit 1; }; done; finish_step 4_readthrough_score; }
# do_step <step> <description> <command...>
do_step() {
  local id=$1 what=$2 rc=0; shift 2
  "$PYTHON" -I config/check_outputs.py "$RES" "$id" || rc=$?
  if [ $rc = 0 ]; then echo "[$(date +%T)] $what: already done"
  elif [ $rc = 3 ]; then echo "[$(date +%T)] $what"; "$@"
  else exit 1; fi
}
do_step 2_riboseq_processing      "step 2: Ribo-seq features from the per-library counts (~16 min)" bash 2_riboseq_processing/run_step2.sh
do_step 3_readthrough_prediction  "step 3: readthrough prediction (~10 min on 8 cores)"            bash 3_readthrough_prediction/run_step3.sh "$CORES"
do_step 4_readthrough_score       "step 4: tier precision"                                         step4
do_step 5_experiments             "step 5: reporter screen, luciferase, Figures 3 and 6 (~8 min)"  bash 5_experiments/run_experiments.sh
do_step 6_robustness_analyses     "step 6: robustness analyses (~30 min)"                          bash 6_robustness_analyses/run_robustness_analyses.sh
do_step 7_main_figures            "step 7: main Figures 1, 2, 4 (~7 min)"                          bash 7_figures/main/run_main_figures.sh
do_step 7_supplementary_figures   "step 7: supplementary figures from the catalogue (~25 min)"     bash 7_figures/supplementary/run_supplementary_figures.sh
do_step 7_figure5                 "step 7: Figure 5 (~3 min)"                                      bash 7_figures/figure5/run_figure5.sh
do_step 7_supplementary_profiles  "step 7: supplementary figures from profiles (~3 min)"           bash 7_figures/supplementary/run_supplementary_profiles.sh
do_step 8_tables                  "step 8: supplementary tables"                                   bash 8_tables/run_tables.sh
echo "[$(date +%T)] all figures under their paper numbers"; bash 7_figures/collect_paper_figures.sh
echo "[$(date +%T)] done; results in $RES/"
