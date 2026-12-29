#!/usr/bin/env bash
# =============================================================================
# Figure 5 (revised paper): 449 genes in two blocks (restricted / broad canonical translation), 8 gene clusters, with
# annotation tracks, GO terms and expression violins.
# Usage (from SCR_insects_paper/):  bash 7_figures/figure5/run_figure5.sh
# Needs   step 3 (catalogue). Time ~5 min, ~3 GB RAM.
# Results results/7_figures/figure5/Figure5.pdf (+ .png)
#         two_block/tables/  cluster membership, stability, GO terms, violin values, per-gene tracks
#         work/              annotation tracks input and the earlier per-sample calls (still used by Suppl. Fig. S34)
# NOT recomputed here: the per-gene x library SCR calls of this figure (background model, coverage / drop-off thresholds,
# sampling sufficiency). They are shipped as data (1_input_data/computed/figure5_calls.tar.gz).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
. config/paths.sh
export SCR_WP="$WP" PYTHONDONTWRITEBYTECODE=1
# K=7/4 and tiers 12,9,6 apply ONLY to the earlier per-sample clustering of steps 1-3 (fig5_upstream_clustering.R: its
# col_annotation and ref/ tables feed the annotation tracks and Suppl. Fig. S34). The two-block Figure 5 (steps 5-6) cuts its own
# trees into 2 + 6 clusters in 1_clusters_GO.R and does not read these variables.
export FIG5_K_GENES=7 FIG5_K_SAMPLES=4 FIG5_TIER_BOUNDARIES=12,9,6
ROOT=$(pwd); D=$ROOT/7_figures/figure5; RS="Rscript --vanilla"
O=$RESULTS/7_figures/figure5; L=$RESULTS/logs
[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
mkdir -p "$O"/work/{ref,upstream,input,output} "$L"
O=$(cd "$O" && pwd); W=$O/work; LOG=$(cd "$L" && pwd)/7_figure5.log; : > "$LOG"
IN=$(cd "$FIG5_IN" && pwd); WPA=$(cd "$WP" && pwd); AI=$WPA/data/inputs
T3=$RESULTS/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv
[ -s "$T3" ] || { echo "STOP: missing $T3 (run step 3 first)"; exit 1; }
step() { echo "[$(date +%T)] $*" | tee -a "$LOG"; }

step "1. candidate table"
$RS - "$T3" "$W/ref" >> "$LOG" 2>&1 <<'EOF1'
a <- commandArgs(TRUE); t3 <- read.delim(a[1], check.names = FALSE, stringsAsFactors = FALSE)
out <- t3[, setdiff(names(t3), c("cds_density", "matched_negatives", "low_reference_support"))]
for (f in c("three_models_joint_Jungreis_with_col_names_version5.tsv", "three_models_joint_Jungreis_with_col_names_version6_with_reb.tsv"))
  write.table(out, file.path(a[2], f), sep = "\t", quote = FALSE, row.names = FALSE)
cat("T3:", nrow(t3), "\n")
EOF1
step "2. per-sample calls, heatmap matrix, clustering"
( cd "$W/upstream" && $RS "$D/fig5_upstream_clustering.R" "$IN/up_inputs" "$W/ref" s2_wt_harr30 >> "$LOG" 2>&1 ) || { step "FAILED: see $LOG"; exit 1; }
step "3. expression table for the violins"
$RS - "$IN/in/all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv" "$IN/rna_counts_main_second.tsv" \
  "$IN/in/metadata_table_percentage_mapped_reads.tsv" "$W/ref/counts_ribo_corrected_rna_featurecounts.tsv" >> "$LOG" 2>&1 <<'EOF2'
a <- commandArgs(TRUE); B <- read.delim(a[1]); A <- read.delim(a[2]); m <- read.delim(a[3])
rna <- intersect(m$name_in_gene_counts[m$Library.type == "rna"], names(A))
out <- merge(B, A[, c("cds_id", rna)], "cds_id")
write.table(out, a[4], sep = "\t", quote = FALSE, row.names = FALSE)
cat("counts: ribo", ncol(B) - 6, "+ rna", length(rna), "columns;", nrow(out), "rows\n")
EOF2
step "4. inputs of the annotation tracks"
for f in "$AI"/scr-fig4/input/*; do ln -sfn "$f" "$W/input/"; done
ln -sfn "$W/upstream/col_annotation_8_and_more_version2.tsv" "$W/input/col_annotation_8_and_more_version2.tsv"
CALLS=$(cd "$CI/figure5_calls" && pwd); B=$O/two_block; mkdir -p "$B/figures" "$B/tables"
step "5. clusters, stability, GO terms"
$RS "$D/1_clusters_GO.R" "$CALLS" "$B" "$IN/up_inputs" >> "$LOG" 2>&1 || { step "FAILED (clusters): see $LOG"; exit 1; }
step "6. figure"
$RS "$D/2_figure.R" "$CALLS" "$B" "$W" "$IN" "$AI/c21_counts/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv" \
  "$AI/scr-fig4/input/TE_with_SCR.tsv" >> "$LOG" 2>&1 || { step "FAILED (figure): see $LOG"; exit 1; }
cp "$B/figures/Figure5.pdf" "$B/figures/Figure5.png" "$O"/
finish_step 7_figure5
step "done: $O/Figure5.pdf"
