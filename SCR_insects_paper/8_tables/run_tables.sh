#!/usr/bin/env bash
# Step 8: Supplementary Tables T1-T15, T17 and T18 as TSV files and as one Excel file (captions, column definitions).
# Usage (from SCR_insects_paper/): bash 8_tables/run_tables.sh      Time: < 1 min.   Needs steps 3 to 7.
# Output: results/8_tables/T1.tsv ... T18.tsv (without T16), captions.tsv, Supplementary_Tables.xlsx (nothing is overwritten)
set -euo pipefail
cd "$(dirname "$0")/.."
. config/results_folder.sh; mkdir -p "$RES/logs"
Rscript --vanilla 8_tables/1_supplementary_tables.R > "$RES/logs/8_tables.log" 2>&1 || { echo "FAILED: see $RES/logs/8_tables.log"; exit 1; }
"$PYTHON" -I 8_tables/2_tables_to_excel.py "$RES/8_tables" "$RES/8_tables/Supplementary_Tables.xlsx" >> "$RES/logs/8_tables.log" 2>&1
finish_step 8_tables
grep -E '^  T|Suppl. tables' "$RES/logs/8_tables.log"
