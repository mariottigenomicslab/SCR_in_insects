#!/usr/bin/env python3
"""List every input the release still reads from the working project (WP), with size and checksum.

Usage (from SCR_insects_paper/):  python3 -I 1_input_data/make_manifest.py [WP] > 1_input_data/MANIFEST.tsv
Read-only. The list below was built by reading the release code (config/paths.sh, config/paths.R and every
file.path(WP, ...) / $WP/... reference in steps 2-8, 2026-12-04); it is NOT a trace of a run, so a file opened
only through a constructed name could be missing (see the 'how_found' column).

Columns
  path       relative to the working project
  kind       file | folder (a folder lists its files, total size and one checksum over all files)
  steps      release steps that read it
  variable   name in config/paths.sh / paths.R / the runner, or the script that reads it
  origin     author_input       = data received from the authors (data/inputs, curated repo)
             project_config     = small table/figure element written in the working project (config/)
             published          = file of the published paper (docs/manuscript)
             computed_shipped   = made outside the release; now shipped as data (1_input_data/computed/, used by
                                  default; generators in 1_input_data/generators/). The path is where it was packed from.
             computed_elsewhere = made by working-project code that is NOT (yet) in the release -> must be either
                                  computed by the release or shipped as data
             release_duplicate  = the release now makes the same file itself (could be switched to the release output)
  n_files, bytes, md5   md5 of the file; for a folder, md5 of the sorted "relative path  md5" lines
  note
"""
import hashlib, os, sys

WP = sys.argv[1] if len(sys.argv) > 1 else "../.."
A = "data/inputs/curated_repo/genome_annotation_files/"
T = "data/inputs/curated_repo/tables/"
F = "data/inputs/figures/"
V6 = "results/versions/V06_unique_without_Chen/"
OQ = "results/sensitivity/OQ63_unique_reads/"

# path, steps, variable, origin, note, how_found
ENTRIES = [
    # ---- step 2: Ribo-seq processing --------------------------------------------------------------------------
    (A + "main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf", "2", "ANNOT_DIR (1_psite_counts_per_library.py)", "author_input", "BAM mode only", "code"),
    (A + "second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf", "2", "EXT_GTF; ANNOT_DIR", "author_input", "", "code"),
    (A + "region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf", "2", "ANNOT_DIR", "author_input", "BAM mode only", "code"),
    (A + "true_negatives_second_orf_6_5utr_0_3utr_one_transcript_per_gene.gtf", "2", "ANNOT_DIR", "author_input", "BAM mode only", "code"),
    (A + "region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_true_negatives.gtf", "2", "ANNOT_DIR", "author_input", "BAM mode only", "code"),
    ("data/inputs/p_offset_per_sample.tsv", "2", "SAMPLES", "author_input", "libraries and read-length / P-site rules", "code"),
    ("data/inputs/project_count.txt", "2", "PROJECTS", "author_input", "", "code"),
    ("data/inputs/p_offsets", "2", "OFFSETS_DIR", "author_input", "per-library P-site offsets", "code"),
    ("config/excluded_duplicate_samples.tsv", "2,8", "DUPLICATES", "project_config", "4 libraries deposited twice", "code"),
    ("config/p_offset_corrections.tsv", "2", "OFFSET_CORRECTIONS", "project_config", "", "code"),
    ("data/inputs/main_orf_stop_codon.gtf", "2", "STOP_GTF", "author_input", "", "code"),
    (T + "flybase_scr_genes_converted_to_old_version.tsv", "2,3,7", "CONSERVED; conserved_scr_genes; fig4_panels.R", "author_input", "known (conserved) readthrough genes", "code"),
    (T + "CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv", "2,3,7", "TX2GENE; transcript_gene; fig2/s04/s10/s32", "author_input", "transcript -> gene -> symbol", "code"),
    (OQ + "unique_library_sizes.tsv", "2", "BAM_PASS", "computed_shipped", "output of the BAM passes 2.1-2.3 (made by the release with --from-bams; shipped because BAMs are not public here)", "code"),
    (OQ + "c03", "2", "BAM_PASS/c03/{all,ultrastop}", "computed_shipped", "per-library P-site counts (76 libraries); same as above", "code"),
    (OQ + "c08", "2", "BAM_PASS/c08", "computed_shipped", "per-library stop-spanning reads; same as above", "code"),
    # ---- step 3: readthrough prediction (config/paths.R) ------------------------------------------------------
    ("data/inputs/second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins_with_true_negatives_with_lengths.gtf", "3", "extension_lengths_gtf", "author_input", "", "code"),
    ("data/inputs/genes_with_stop_codon_in_CDS_Jungreis2016.tsv", "3", "genes_stop_in_cds", "author_input", "", "code"),
    (T + "info_about_positions_main.tsv", "3", "conservation_main", "author_input", "score component: conservation of the main stop", "code"),
    (T + "info_about_positions_second.tsv", "3", "conservation_second", "author_input", "score component: conservation of the second stop", "code"),
    ("results/shared/c09_codon_usage/info_about_metrics_codon_usage.tsv", "3", "codon_usage", "computed_shipped", "score component; working-project component C09", "code"),
    ("results/shared/c04_stop_variants/stop_to_sense_genes.tsv", "3", "stop_to_sense", "computed_shipped", "score component; working-project component C04", "code"),
    ("results/shared/c18_screening_hits/screening_hits_medium_vs_low.tsv", "3", "screening_hits", "computed_shipped", "score component; reporter-screen hits (C18; cf. step 5)", "code"),
    ("results/versions/V04_marco/validation/cv5x5/folds.tsv", "3", "reference_folds", "computed_shipped", "cross-validation folds reused (= V05 cv_folds.tsv); random split, so shipped as data", "code"),
    ("results/common/corrected_processing/c03/all/features.tsv", "3", "features_all (V05 only)", "computed_elsewhere", "used only with SCR_ANALYSIS=V05; V06 reads release step 2", "code"),
    ("results/common/corrected_processing/c03/ultrastop/features.tsv", "3", "features_ultrastop (V05 only)", "computed_elsewhere", "as above", "code"),
    ("results/common/corrected_processing/c08/SCR_supported_reads_all_genes.tsv", "3", "stop_spanning_reads (V05 only)", "computed_elsewhere", "as above", "code"),
    ("results/common/corrected_processing/c08/peak_at_second_stop.txt", "3", "second_stop_peak (V05 only)", "computed_elsewhere", "as above", "code"),
    (V6 + "compute/c03/all/features.tsv", "3", "features_all (fallback)", "release_duplicate", "used only if release step 2 has not been run (verified identical)", "code"),
    (V6 + "compute/c03/ultrastop/features.tsv", "3", "features_ultrastop (fallback)", "release_duplicate", "as above", "code"),
    (V6 + "compute/c08/SCR_supported_reads_all_genes.tsv", "3", "stop_spanning_reads (fallback)", "release_duplicate", "as above", "code"),
    (V6 + "compute/c08/peak_at_second_stop.txt", "3", "second_stop_peak (fallback)", "release_duplicate", "as above", "code"),
    # ---- step 5: experiments (run_experiments.sh; maintained by another session) ------------------------------
    ("data/inputs/scr-fig4/input/codon_rt_analysis_DGM.tsv", "5", "SCREEN_ASRUN_TABLE", "author_input", "original output of the statistics (check only)", "code"),
    ("config/fig3_screen_luciferase/luciferase_constructs.tsv", "5", "CONSTRUCTS", "project_config", "", "code"),
    ("config/suppl_wetlab/s27_s28_confidence.tsv", "5", "CONFIDENCE", "project_config", "transcribed from the paper", "code"),
    (F + "amino_acids.tsv", "5,7", "AMINO_ACIDS; fig4_panels.R", "author_input", "codon -> amino acid", "code"),
    # ---- step 6: robustness analyses ----------------------------------------------------------------------------
    (OQ + "V05/fsc/cv5x5/heldout_probs_A1w.tsv.gz", "6,8", "WITH_HELDOUT; compare_with_GSE99920", "computed_shipped", "same pipeline WITH GSE99920 (76 libraries)", "code"),
    (OQ + "V05/folds.tsv", "6,8", "WITH_FOLDS; compare_with_GSE99920", "computed_shipped", "as above", "code"),
    (OQ + "V05/score/tables/c06_scoring/scored_candidates_T3.tsv", "6", "WITH_T3", "computed_shipped", "as above", "code"),
    ("results/versions/V04_marco/compute_NH1/c05_ml", "6", "WITH_MODEL_INPUTS", "computed_shipped", "model inputs of the with-GSE99920 run", "code"),
    # ---- step 7: figures --------------------------------------------------------------------------------------
    (V6 + "compute/c10_agg_unique_SELML_without_Chen", "7", "METAGENE_AGG", "computed_shipped", "Fig. 1F metagene average (one transcript per gene)", "code"),
    (V6 + "compute/c10_full_unique_SELML", "6,7", "PROFILES/windows", "computed_shipped", "per-library windows (only the non-.full.npz files are packed)", "code"),
    (V6 + "compute/c10_regions_unique_SELML", "7", "PROFILES/regions", "computed_shipped", "per-library region densities", "code"),
    (V6 + "compute/c10_te_counts_SELML/stop_region", "7", "PROFILES/stop_region", "computed_shipped", "counts near the stop codon (S38)", "code"),
    ("results/common/annotation/SEL_ML_5UTR_CDS_3UTR_r5.57.gtf", "7", "PROFILES (c10_regions_groups.py)", "computed_shipped", "annotation of the region join", "code"),
    (V6 + "compute/c21_fig5/up_inputs", "7", "FIG5_IN/up_inputs", "computed_shipped", "Figure 5 per-sample tables (links are packed as files)", "code"),
    (V6 + "compute/c21_fig5/in/all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv", "7", "FIG5_IN/in", "computed_shipped", "Ribo-seq counts for the expression violins", "code"),
    (V6 + "compute/c21_fig5/in/metadata_table_percentage_mapped_reads.tsv", "7", "FIG5_IN/in", "computed_shipped", "sample table of the Figure 5 run", "code"),
    (V6 + "compute/c10_te_counts_SELML/rna_counts_main_second.tsv", "7", "FIG5_IN", "computed_shipped", "RNA-seq counts", "code"),
    (V6 + "figures/*/R03_training_class_coverage/expression_weighting/figure_data_weights.tsv", "6", "FIG5_IN/expression_weights.tsv", "computed_shipped", "expression weights (Suppl. Fig. S7)", "code"),
    ("results/common/corrected_processing/c10_regions", "7", "S40_PROFILES/regions", "computed_shipped", "read-length profiles, APPRIS transcript set (S40)", "code"),
    ("data/inputs/figures/main_orf_CDS_UTR_appris_selected_one_transcript_per_gene_corrected_suitable_for_metagene.gtf", "7", "S40_PROFILES", "computed_shipped", "annotation of the S40 join (shipped in the archive)", "code"),
    ("data/inputs/scr-fig4/input", "7", "run_figure5.sh", "author_input", "gene and sample annotations of Figure 5", "code"),
    ("data/inputs/c21_counts/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv", "7", "run_figure5.sh", "author_input", "", "code"),
    ("results/shared/fig4_proteomics/fig4_final_data.rds", "7", "FIG4_PEPTIDE_CACHE", "computed_shipped", "cached extract of the 1.5 GB peptide table (step 5 proteomics)", "code"),
    (T + "3utrs_length", "7", "fig1_BCDE.R, fig2_panels.R, s10", "author_input", "", "code"),
    (T + "5utrs_length", "7", "fig1_BCDE.R, fig2_panels.R", "author_input", "", "code"),
    (F + "table_for_r_with_all_sequences_with_more_info.tsv", "7,8", "fig2_panels.R, s16; 1_supplementary_tables.R", "author_input", "stop-codon context sequences", "code"),
    (F + "info_about_metrics_background2.tsv", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "AiUPred_summary.tsv", "7", "fig2_panels.R", "author_input", "disorder prediction", "code"),
    (F + "info_about_positions_main_with_gaps.tsv", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "info_about_positions_second_with_gaps.tsv", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "info_about_positions_3UTR_with_gaps.tsv", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf", "7", "fig2_panels.R", "author_input", "RNA structure (RNAz)", "code"),
    (F + "CDS_local_coordinates.gtf", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "Dm6_all_genes_transcript_liftover.gtf", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "all_gene_ids_used_in_rnaz_search.tsv", "7", "fig2_panels.R", "author_input", "", "code"),
    (F + "transcripts_stop_codons_true_negative_all.txt", "7", "fig4_panels.R", "author_input", "", "code"),
    (F + "transcript_length_main_second.txt", "7", "fig4_panels.R, s32", "author_input", "", "code"),
    ("data/inputs/c21_counts/three_sourses_annotation_3UTR_extension.csv", "7", "s08_venn_page.R", "author_input", "published readthrough gene sets: Jungreis 2011, Dunn 2013, Jungreis 2016", "code"),
    ("data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv", "5", "15_boost_rtqpcr.R", "author_input", "RT-qPCR and Rluc per replicate (boosting figure, main Fig. 6)", "code"),
    ("data/inputs/fig5_upstream/slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv", "7", "s23_go_enrichment_page.R", "author_input", "GO background (APPRIS-based; open point, PROGRESS session f5)", "code"),
    ("data/inputs/suppl_figs/PhyloCSF3Frames.dmel5.57.dm3.tsv", "7", "s31_phylocsf_page.R", "author_input", "", "code"),
    ("data/inputs/suppl_figs/deeploc_main_results_20260408-200741.csv", "7", "s32_deeploc_page.R", "author_input", "DeepLoc2 predictions", "code"),
    ("data/inputs/suppl_figs/deeploc_main_second_selected_all_chunks_version2.csv", "7", "s32_deeploc_page.R", "author_input", "DeepLoc2 predictions", "code"),
    ("config/figure1_layout/BC_reference_geometry.json", "7", "fig1_reference_layout.R", "project_config", "", "code"),
    ("config/figure1_layout/tier_stop_icons.pdf", "7", "fig1_reference_layout.R", "project_config", "", "code"),
    ("config/figure2_layout/legend_I.pdf", "7", "fig2_reference_layout.R", "project_config", "", "code"),
    ("config/figure2_layout/legend_L.pdf", "7", "fig2_reference_layout.R", "project_config", "", "code"),
    ("config/figure4_layout/legend_A.pdf", "7", "fig4_reference_layout.R", "project_config", "", "code"),
    ("config/figure4_layout/legend_B.pdf", "7", "fig4_reference_layout.R", "project_config", "", "code"),
    ("config/figure4_layout/legend_C.pdf", "7", "fig4_reference_layout.R", "project_config", "", "code"),
    ("config/figure4_layout/legend_D.pdf", "7", "fig4_reference_layout.R", "project_config", "", "code"),
    # ---- step 8: tables ---------------------------------------------------------------------------------------
    ("config/upstream_samples.tsv", "8", "1_supplementary_tables.R", "project_config", "", "code"),
    (T + "three_models_joint_Jungreis_with_col_names_version6_with_reb.tsv", "8", "1_supplementary_tables.R", "author_input", "", "code"),
    ("data/reference_outputs/three_models_joint_Jungreis_with_col_names_version5.tsv", "8", "1_supplementary_tables.R", "published", "reference output of the authors", "code"),
]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


print("path\tkind\tsteps\tvariable\torigin\tn_files\tbytes\tmd5\tnote\thow_found")
seen = set()
for path, steps, var, origin, note, how in ENTRIES:
    assert path not in seen, path
    seen.add(path)
    full = os.path.join(WP, path)
    if "*" in path:
        import glob
        full, = glob.glob(full)
    if os.path.isdir(full):
        lines, size = [], 0
        for root, _, files in os.walk(full):
            for fn in files:
                p = os.path.join(root, fn)
                size += os.path.getsize(p)
                lines.append(f"{os.path.relpath(p, full)}  {md5(p)}")
        lines.sort()
        row = ("folder", len(lines), size, hashlib.md5("\n".join(lines).encode()).hexdigest())
    elif os.path.isfile(full):
        row = ("file", 1, os.path.getsize(full), md5(full))
    else:
        row = ("MISSING", 0, 0, "-")
    print("\t".join(map(str, (path, row[0], steps, var, origin, row[1], row[2], row[3], note, how))))
