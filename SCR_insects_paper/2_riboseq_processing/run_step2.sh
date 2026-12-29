#!/usr/bin/env bash
# =============================================================================
# Step 2: Ribo-seq processing, from aligned reads (BAM) to per-gene features (uniquely mapped reads, 67 libraries).
#
# Usage (from the folder SCR_insects_paper/):
#   bash 2_riboseq_processing/run_step2.sh               parts 2.4-2.5 only (~16 min): start from the per-library
#                                                        counts of the BAM passes (config/paths.sh: BAM_PASS)
#   bash 2_riboseq_processing/run_step2.sh --from-bams [workers]
#                                                        parts 2.1-2.5: read every BAM (several hours; needs BAM_ROOT)
#
# Parts
#   2.1 P-site counts per library and nucleotide, uniquely mapped reads, all genes + ultrastop genes   (BAM)
#   2.2 library sizes counted from uniquely mapped reads only (denominator of "reads per million")    (BAM)
#   2.3 reads spanning the stop codon, per library                                                      (BAM)
#   2.4 leave out GSE99920 (Chen2017); average the 67 libraries, remove noise, compute 32 features per gene
#   2.5 footprint peak at the second stop codon (from the 67-library average)
#
# Results: results/2_riboseq_processing/{all,ultrastop}/features.tsv, c08/{peak_at_second_stop.txt,
#   SCR_supported_reads_all_genes.tsv}. Nothing is overwritten: the script stops if the output folder exists.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
. config/paths.sh
export PYTHONDONTWRITEBYTECODE=1
PY="$PLASTID_PY -I"; S=2_riboseq_processing
O=$RESULTS/2_riboseq_processing; L=$RESULTS/logs
[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
need_python numpy pandas scipy; [ "${1:-}" != "--from-bams" ] || need_python plastid pysam
mkdir -p "$O" "$L"
step() { echo "[$(date +%T)] $*"; }
run()  { local log=$1; shift; "$@" > "$L/2_$log.log" 2>&1 || { step "FAILED: see $L/2_$log.log"; exit 1; }; }

if [ "${1:-}" = "--from-bams" ]; then
  W=${2:-4}; : "${BAM_ROOT:?set BAM_ROOT (folder with the aligned Ribo-seq BAM files)}"
  B=$O/bam_pass; mkdir -p "$B/c03" "$B/c08"
  COMMON=(--bam-root "$BAM_ROOT" --mode corrected --samples "$SAMPLES" --projects "$PROJECTS" --offsets-dir "$OFFSETS_DIR"
          --duplicates "$DUPLICATES" --offset-corrections "$OFFSET_CORRECTIONS" --annot-dir "$ANNOT_DIR" --unique-only --workers "$W")
  for gs in all ultrastop; do
    step "2.1 P-site counts, $gs genes (reads every BAM)"
    run 1_counts_$gs $PY $S/1_psite_counts_per_library.py "${COMMON[@]}" --gene-set $gs --out "$B/c03/$gs"
  done
  step "2.2 unique library sizes (reads every BAM)"
  run 2_library_sizes $PY $S/2_unique_library_sizes.py --c03-dir "$B/c03/all" --bam-root "$BAM_ROOT" \
      --out "$B/unique_library_sizes.tsv" --workers "$W"
  step "2.3 stop-spanning reads (reads every BAM)"
  run 3_stop_reads $PY $S/3_stop_codon_reads.py --mode corrected --c03-dir "$B/c03/all" --bam-root "$BAM_ROOT" \
      --out "$B/c08" --workers "$W" --unique-only --sample-scale "$B/unique_library_sizes.tsv" \
      --stop-gtf "$STOP_GTF" --offsets-dir "$OFFSETS_DIR" --offset-corrections "$OFFSET_CORRECTIONS" --ext-gtf "$EXT_GTF"
  BAM_PASS=$B
else
  step "2.1-2.3 skipped: using the BAM-pass outputs in $BAM_PASS"
fi
LIB=$BAM_PASS/unique_library_sizes.tsv

for gs in all ultrastop; do
  step "2.4 $gs genes: leave out $EXCLUDED_PROJECT, average libraries, remove noise, compute features"
  I=$BAM_PASS/c03/$gs; D=$O/$gs; mkdir -p "$D"
  cp "$I/transcripts.tsv" "$D/"; [ -f "$I/transcripts_without_three_regions.txt" ] && cp "$I/transcripts_without_three_regions.txt" "$D/"
  awk -F'\t' -v x="$EXCLUDED_PROJECT" 'NR == 1 || $1 != x' "$I/samples.tsv" > "$D/samples.tsv"
  ln -sfn "$(cd "$I/counts" && pwd)" "$D/counts"            # per-library counts: linked, never modified
  step "    $(( $(wc -l < "$D/samples.tsv") - 1 )) libraries"
  run 4_features_$gs $PY $S/4_aggregate_features.py --in "$D" --out "$D/features.tsv" --sample-scale "$LIB" \
      --conserved "$CONSERVED" --tx2gene "$TX2GENE"
done

step "2.5 peak at the second stop (67 libraries) + stop-spanning reads without $EXCLUDED_PROJECT"
mkdir -p "$O/c08"
run 5_peak $PY $S/3_stop_codon_reads.py --mode corrected --c03-dir "$O/all" --out "$O/c08" --peak-only --sample-scale "$LIB" \
    --stop-gtf "$STOP_GTF" --offsets-dir "$OFFSETS_DIR" --offset-corrections "$OFFSET_CORRECTIONS" --ext-gtf "$EXT_GTF"
awk -F'\t' -v x="$EXCLUDED_PROJECT" 'NR == 1 || $1 != x' "$BAM_PASS/c08/SCR_supported_reads_all_genes.tsv" \
    > "$O/c08/SCR_supported_reads_all_genes.tsv"
finish_step 2_riboseq_processing
step "step 2 done -> $O"
