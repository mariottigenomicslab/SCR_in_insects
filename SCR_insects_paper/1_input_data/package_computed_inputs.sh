#!/usr/bin/env bash
# =============================================================================
# MAINTAINER TOOL (not needed to reproduce the paper): pack the computed inputs that the release ships as data.
#
# The release needs 13 inputs that are made by long or BAM-dependent computations (Ribo-seq counts per library,
# score components, the fixed cross-validation folds, the comparison with GSE99920, Fig. 1F / Fig. 4 caches).
# They are shipped ready-made (default), and the scripts that make them are in generators/ (see README.md).
#
# Usage (from SCR_insects_paper/):  bash 1_input_data/package_computed_inputs.sh
# Reads   the original analysis folder (WP in config/paths.sh): the files listed below (read-only)
# Writes  1_input_data/computed/<name>.tar.gz          one archive per input group (shipped; not in git -> Zenodo)
#         1_input_data/computed/ARCHIVES.md5           checksum of every archive
#         1_input_data/CONTENTS.md5                    checksum of every file inside the archives (in git)
# Stops if 1_input_data/computed/ exists (nothing is overwritten). Time ~3 min; ~300 MB.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
WP=../..
C=1_input_data/computed; T=1_input_data/.pack_tmp
[ -e "$C" ] && { echo "STOP: $C exists (nothing is overwritten)"; exit 1; }
[ -e "$T" ] && { echo "STOP: $T exists (left over from an interrupted run; remove it by hand)"; exit 1; }
mkdir -p "$C" "$T"

# put <group> <relative path inside the group> <source in the original analysis folder>  (links: nothing is copied twice)
put() { mkdir -p "$T/$1/$(dirname "$2")"; ln -s "$(cd "$WP" && pwd)/$3" "$T/$1/$2"; }

# 1. Ribo-seq per-library counts from uniquely mapped reads, 76 libraries (step 2; made by run_step2.sh --from-bams)
put riboseq_unique_counts c03                          results/sensitivity/OQ63_unique_reads/c03
put riboseq_unique_counts c08                          results/sensitivity/OQ63_unique_reads/c08
put riboseq_unique_counts unique_library_sizes.tsv     results/sensitivity/OQ63_unique_reads/unique_library_sizes.tsv
# 2. score components (step 3)
put score_components stop_to_sense_genes.tsv           results/shared/c04_stop_variants/stop_to_sense_genes.tsv
put score_components info_about_metrics_codon_usage.tsv results/shared/c09_codon_usage/info_about_metrics_codon_usage.tsv
put score_components screening_hits_medium_vs_low.tsv  results/shared/c18_screening_hits/screening_hits_medium_vs_low.tsv
# 3. fixed cross-validation folds (step 3; a random split, so the published numbers depend on it)
put cv_folds_reference folds.tsv                       results/versions/V04_marco/validation/cv5x5/folds.tsv
# 4. the same analysis WITH the GSE99920 libraries (steps 6 and 8: Suppl. Fig. S3, Table T2 second block)
put with_GSE99920 heldout_probs_A1w.tsv.gz             results/sensitivity/OQ63_unique_reads/V05/fsc/cv5x5/heldout_probs_A1w.tsv.gz
put with_GSE99920 folds.tsv                            results/sensitivity/OQ63_unique_reads/V05/folds.tsv
put with_GSE99920 scored_candidates_T3.tsv             results/sensitivity/OQ63_unique_reads/V05/score/tables/c06_scoring/scored_candidates_T3.tsv
put with_GSE99920 model_inputs                         results/versions/V04_marco/compute_NH1/c05_ml
# 5. figure caches (step 7)
for f in $(ls "$WP/results/versions/V06_unique_without_Chen/compute/c10_agg_unique_without_Chen"); do
  put fig1F_metagene_aggregate "$f"                    "results/versions/V06_unique_without_Chen/compute/c10_agg_unique_without_Chen/$f"; done
put fig4_proteomics_cache fig4_final_data.rds          results/shared/fig4_proteomics/fig4_final_data.rds

for g in $(ls "$T"); do
  ( cd "$T" && tar --dereference --sort=name --owner=0 --group=0 --numeric-owner --mtime='2026-12-04 00:00:00' -cf - "$g" ) \
    | gzip -6 -n > "$C/$g.tar.gz"
  echo "[$(date +%T)] $g.tar.gz $(du -h "$C/$g.tar.gz" | cut -f1)"
done
( cd "$C" && md5sum *.tar.gz ) > "$C/ARCHIVES.md5"
( cd "$T" && find -L . -type f | sed 's#^\./##' | LC_ALL=C sort | xargs md5sum ) > 1_input_data/CONTENTS.md5
find "$T" -type l -delete; find "$T" -depth -type d -empty -delete     # only links and empty folders: no data touched
echo "done: $(du -sh "$C" | cut -f1) in $C; $(wc -l < 1_input_data/CONTENTS.md5) files"
