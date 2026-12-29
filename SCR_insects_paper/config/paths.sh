# =============================================================================
# Paths for the shell/Python steps (step 2). Counterpart of config/paths.R; edit here if your data are elsewhere.
# All paths are relative to the folder SCR_insects_paper/ (the runners always cd there).
#
# Author inputs are read from 1_input_data/source/ (same layout as the original working project; see config/paths.R).
# =============================================================================
WP=1_input_data/source                              # mirror of the inputs (layout of the original working project)
[ -f config/local.env ] && . config/local.env   # sets PLASTID_PY (Python with plastid) and BAM_ROOT
export PLASTID_PY=${PLASTID_PY:-python3}             # Python with numpy, pandas, scipy (plastid and pysam only for --from-bams)
# need_python <module...>: called by the runners that use PLASTID_PY, before any output is written
need_python() { local m; for m in "$@"; do "$PLASTID_PY" -I -c "import $m" 2>/dev/null || {
  echo "STOP: $PLASTID_PY has no Python module '$m'. Set PLASTID_PY in config/local.env (see config/local.env.example)" >&2; exit 1; }; done; }
. config/results_folder.sh                          # RES = RESULTS = results folder, as an absolute path

# ---- computed inputs shipped as data (1_input_data/computed/*.tar.gz; unpacked and checked on first use) ---------
# To use inputs you rebuilt yourself (1_input_data/generators/), point the variables below to them.
CI=1_input_data/computed_unpacked
bash 1_input_data/unpack_computed_inputs.sh || { echo "STOP: computed inputs not available (see 1_input_data/README.md)" >&2; exit 1; }

# ---- annotation and offsets (inputs of every step-2 script) ----------------------------------------------------
ANNOT_DIR=$WP/data/inputs/curated_repo/genome_annotation_files
SAMPLES=$WP/data/inputs/p_offset_per_sample.tsv          # libraries and their read-length / P-site rules
PROJECTS=$WP/data/inputs/project_count.txt
OFFSETS_DIR=$WP/data/inputs/p_offsets
DUPLICATES=$WP/config/excluded_duplicate_samples.tsv     # 4 libraries deposited twice (removed)
OFFSET_CORRECTIONS=$WP/config/p_offset_corrections.tsv
STOP_GTF=$WP/data/inputs/main_orf_stop_codon.gtf
EXT_GTF=$ANNOT_DIR/second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf
CONSERVED=$WP/data/inputs/curated_repo/tables/flybase_scr_genes_converted_to_old_version.tsv
TX2GENE=$WP/data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv

# ---- the outputs of the BAM passes (parts 2.1-2.3), used when the BAMs are not available ---------------------
# Per-library P-site counts from uniquely mapped reads (76 libraries), the unique library sizes, and the
# per-library stop-spanning reads. Made by parts 2.1-2.3 (`run_step2.sh --from-bams`).
BAM_PASS=$CI/riboseq_unique_counts
EXCLUDED_PROJECT=${SCR_EXCLUDED_PROJECT:-Chen2017}      # GSE99920 (RNase T1), excluded from the final analysis
                                                        # (SCR_EXCLUDED_PROJECT=none keeps all 76 libraries: generator of the with-GSE99920 data)

# ---- figures (step 7) ------------------------------------------------------------------------------------------
# Fig. 1F metagene aggregate (uniquely mapped reads, 67 libraries, one transcript per gene; made from per-library BAM arrays, see 7_figures/README)
METAGENE_AGG=$CI/fig1F_metagene_aggregate_SELML
# Per-library Ribo-seq profiles and the Figure 5 per-sample tables (one transcript per gene; unique reads)
PROFILES=$CI/riboseq_gene_profiles
FIG5_IN=$CI/figure5_inputs
S02_PROFILES=$CI/riboseq_read_length_profiles       # APPRIS transcript set (Suppl. Fig. S2 only)
export FIG5_TE_NORM=${FIG5_TE_NORM:-separate}       # TMM within each library type (Fig. 5, S13, S50)
# Fig. 4: per-gene proteomics table (cached extract of the 1.5 GB peptide table; see 5_experiments/)
FIG4_PEPTIDE_CACHE=$CI/fig4_proteomics_cache/fig4_final_data.rds
# Text-size / label fixes of the revised figures (1 = on); must match the figures of the final paper
FIG_REVISION_FIXES=${FIG_REVISION_FIXES:-0}
