#!/usr/bin/env bash
# =============================================================================
# MAINTAINER TOOL: pack the inputs of Figure 1F, Figure 5, Suppl. Figs S9, S11-S15, S35, S36, S38, S41, S42 and
# figures S5/S7 (one transcript per gene, uniquely mapped reads, without GSE99920). Run after
# package_computed_inputs.sh. Adds four archives (S40 included) and appends their checksums; never overwrites an archive.
# Made in the working project from the BAM files by: c10_metagene.py (quantify, aggregate), c10_rna_profiles.py,
# c10_regions_from_profiles.py, c10_te_counts_from_profiles.py (workflow/scripts/).
# Usage (from SCR_insects_paper/):  bash 1_input_data/package_profile_inputs.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
WP=../..; C=1_input_data/computed; T=1_input_data/.pack_tmp2
V=results/versions/V06_unique_without_Chen
GROUPS_NEW="fig1F_metagene_aggregate_SELML riboseq_gene_profiles figure5_inputs riboseq_read_length_profiles"
[ -e "$T" ] && { echo "STOP: $T exists"; exit 1; }
mkdir -p "$T"
put() { [ -e "$WP/$3" ] || { echo "STOP: missing $3"; exit 1; }; mkdir -p "$T/$1/$(dirname "$2")"; ln -s "$(cd "$WP" && pwd)/$3" "$T/$1/$2"; }
# Figure 1F
for f in $(ls "$WP/$V/compute/c10_agg_unique_SELML_without_Chen"); do put fig1F_metagene_aggregate_SELML "$f" "$V/compute/c10_agg_unique_SELML_without_Chen/$f"; done
# per-library windows (not the .full.npz arrays), region densities, stop-region counts, annotation of the region join
for f in $(cd "$WP/$V/compute/c10_full_unique_SELML" && ls | grep -v '\.full\.npz$'); do put riboseq_gene_profiles "windows/$f" "$V/compute/c10_full_unique_SELML/$f"; done
put riboseq_gene_profiles regions                  "$V/compute/c10_regions_unique_SELML"
put riboseq_gene_profiles stop_region              "$V/compute/c10_te_counts_SELML/stop_region"
put riboseq_gene_profiles SEL_ML_5UTR_CDS_3UTR_r5.57.gtf results/common/annotation/SEL_ML_5UTR_CDS_3UTR_r5.57.gtf
# Figure 5: per-sample tables, counts for the expression violins, expression weights (Suppl. Fig. S7)
for f in $(ls "$WP/$V/compute/c21_fig5/up_inputs" | grep -v '\.Rmd$'); do put figure5_inputs "up_inputs/$f" "$V/compute/c21_fig5/up_inputs/$f"; done
for f in all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv metadata_table_percentage_mapped_reads.tsv; do
  put figure5_inputs "in/$f" "$V/compute/c21_fig5/in/$f"; done
put figure5_inputs rna_counts_main_second.tsv      "$V/compute/c10_te_counts_SELML/rna_counts_main_second.tsv"
put figure5_inputs expression_weights.tsv          "$(cd "$WP" && echo "$V"/figures/*/R03_training_class_coverage/expression_weighting/figure_data_weights.tsv)"
# S40: read-length profiles (APPRIS transcript set, DECISIONS S28)
put riboseq_read_length_profiles regions results/common/corrected_processing/c10_regions
put riboseq_read_length_profiles appris_metagene.gtf data/inputs/figures/main_orf_CDS_UTR_appris_selected_one_transcript_per_gene_corrected_suitable_for_metagene.gtf
for g in $GROUPS_NEW; do
  [ -e "$C/$g.tar.gz" ] && { echo "kept existing $g.tar.gz"; continue; }
  ( cd "$T" && tar --dereference --sort=name --owner=0 --group=0 --numeric-owner --mtime='2026-12-07 00:00:00' -cf - "$g" ) | gzip -6 -n > "$C/$g.tar.gz"
  echo "[$(date +%T)] $g.tar.gz $(du -h "$C/$g.tar.gz" | cut -f1)"
  ( cd "$C" && md5sum "$g.tar.gz" ) >> "$C/ARCHIVES.md5"
  ( cd "$T" && find -L "$g" -type f | LC_ALL=C sort | xargs md5sum ) >> 1_input_data/CONTENTS.md5
done
rm -rf "$T"     # holds only links and folders made above
