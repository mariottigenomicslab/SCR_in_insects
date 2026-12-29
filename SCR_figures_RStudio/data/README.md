# data/ - processed input tables

`processed/` holds the processed analysis tables that the notebooks start from, compressed with gzip (`.gz`; R reads
them directly, no need to unpack). Each file is used by every notebook that needs it (one copy only).
They are **unchanged copies** of the files used for the paper's final analysis (V06_unique_without_Chen): the MD5
checksum of each file *after unpacking* equals the checksum of the original, listed below. The copies were made and
verified by `workflow/portable/build_rstudio_package.sh` in the authors' working project.

To check a file yourself after unpacking it: `tools::md5sum("file.tsv")` in R, or `md5sum file.tsv` (Linux),
`md5 file.tsv` (macOS), `CertUtil -hashfile file.tsv MD5` (Windows).

What each file contains, which upstream step made it, and which panels use it: see the section "Where the inputs
come from" of each notebook.

| File (in `processed/`, + `.gz`) | MD5 of the unpacked file = original | Size (bytes) | Original location in the working project | Used by |
|---|---|---|---|---|
| `three_sources_annotation_3UTR_extension.csv` | `d5c8b386ddcde5c6b90097226e61f502` | 102241 | `data/inputs/c21_counts/three_sourses_annotation_3UTR_extension.csv` | FigureS08 |
| `ml_matrix.tsv` | `ae30733fc59a4c226b47b1239da815c4` | 2836111 | `results/versions/V06_unique_without_Chen/tables/c05_ml/ml_matrix.tsv` | FigureS08 |
| `scored_candidates_T3.tsv` | `e3235ba72c6fe6b5c0ab1446a22fc9b7` | 7584351 | `release/SCR_insects_paper/results/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv` | Figure2 Figure1(part2) |
| `extension_lengths.tsv` | `6a8d07019485844bdb3f98a95ee4d1f2` | 193604 | `release/SCR_insects_paper/results/3_readthrough_prediction/model_inputs/extension_lengths.tsv` | Figure2 |
| `ultrastop_features.tsv` | `bc9509cccb9465c38b7eef8e416aa34e` | 906680 | `release/SCR_insects_paper/results/2_riboseq_processing/ultrastop/features.tsv` | Figure1 Figure2 |
| `table_for_r_with_all_sequences_with_more_info.tsv` | `66040f5800f4d3c6951af8dfdf507e37` | 29032055 | `data/inputs/figures/table_for_r_with_all_sequences_with_more_info.tsv` | Figure2 |
| `info_about_metrics_background2.tsv` | `c4071006e8a0e6d830d768a6a7749d7d` | 2325936 | `data/inputs/figures/info_about_metrics_background2.tsv` | Figure2 |
| `AiUPred_summary.tsv` | `9eb880db3c37b57020cda5c87a526081` | 586142 | `data/inputs/figures/AiUPred_summary.tsv` | Figure2 |
| `info_about_positions_main_with_gaps.tsv` | `2bfadfcd46895b32beab6146a92592de` | 26629851 | `data/inputs/figures/info_about_positions_main_with_gaps.tsv` | Figure2 |
| `info_about_positions_second_with_gaps.tsv` | `024cc06a5f50e3a4920b8c63021eca77` | 15819517 | `data/inputs/figures/info_about_positions_second_with_gaps.tsv` | Figure2 |
| `info_about_positions_3UTR_with_gaps.tsv` | `d06dd3ee008af23da86a5298a450463f` | 27298592 | `data/inputs/figures/info_about_positions_3UTR_with_gaps.tsv` | Figure2 |
| `RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf` | `62d11a95f064eab2e977c56e5bcb5d2d` | 7908215 | `data/inputs/figures/RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf` | Figure2 |
| `CDS_local_coordinates.gtf` | `e58d140b4daaec85cf815271e6c08a60` | 3606369 | `data/inputs/figures/CDS_local_coordinates.gtf` | Figure2 |
| `Dm6_all_genes_transcript_liftover.gtf` | `f78fdbc27c699631acecfea2e7c3a9a8` | 5446370 | `data/inputs/figures/Dm6_all_genes_transcript_liftover.gtf` | Figure2 |
| `all_gene_ids_used_in_rnaz_search.tsv` | `fb20f730a0230acfa457ee404c91dcfb` | 155832 | `data/inputs/figures/all_gene_ids_used_in_rnaz_search.tsv` | Figure2 |
| `3utrs_length` | `d04f2d88ec2436f393a0c39d36e8f972` | 475314 | `data/inputs/curated_repo/tables/3utrs_length` | Figure1 Figure2 |
| `5utrs_length` | `f54f8b83f8855a8926b523b980efd8fc` | 466990 | `data/inputs/curated_repo/tables/5utrs_length` | Figure1 Figure2 |
| `CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv` | `579cdad2139348250c591728b1379e15` | 868852 | `data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv` | Figure1 Figure2 |
| `riboseq_features_all_genes.tsv` | `e3e8d447ab7fea10af9cce25760cd304` | 11563733 | `release/SCR_insects_paper/results/2_riboseq_processing/all/features.tsv` | Figure1 |
| `extension_lengths_annotation.gtf` | `72b6fa67c5411290f402a1f88e3ea35b` | 1475957 | `data/inputs/second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins_with_true_negatives_with_lengths.gtf` | Figure1 |
| `genes_with_stop_codon_in_CDS_Jungreis2016.tsv` | `0f9b3ef27b7dc7b3006f24c64f588504` | 75608 | `data/inputs/genes_with_stop_codon_in_CDS_Jungreis2016.tsv` | Figure1 |
| `info_about_positions_main.tsv` | `04a543dfd1e74011a311481301e238a8` | 26629102 | `data/inputs/curated_repo/tables/info_about_positions_main.tsv` | Figure1 |
| `info_about_positions_second.tsv` | `14d38a73697267c0398b0aebc7d16aef` | 15825350 | `data/inputs/curated_repo/tables/info_about_positions_second.tsv` | Figure1 |
| `SCR_supported_reads_all_genes.tsv` | `23a0b99664663809237fc30808a229d8` | 52793962 | `release/SCR_insects_paper/results/2_riboseq_processing/c08/SCR_supported_reads_all_genes.tsv` | Figure1 |
| `peak_at_second_stop.txt` | `efb515e3b75e0f2a5da21add6cb358f7` | 247792 | `release/SCR_insects_paper/results/2_riboseq_processing/c08/peak_at_second_stop.txt` | Figure1 |
| `info_about_metrics_codon_usage.tsv` | `192d036c454bcd908a829760b1dde345` | 1533720 | `release/SCR_insects_paper/1_input_data/computed_unpacked/score_components/info_about_metrics_codon_usage.tsv` | Figure1 |
| `stop_to_sense_genes.tsv` | `69b78c166d616a912acb7f47c65e5aa6` | 870 | `release/SCR_insects_paper/1_input_data/computed_unpacked/score_components/stop_to_sense_genes.tsv` | Figure1 |
| `screening_hits_medium_vs_low.tsv` | `62435392e0a7bcc1d9fb0bd3cf70eaaf` | 2854 | `release/SCR_insects_paper/1_input_data/computed_unpacked/score_components/screening_hits_medium_vs_low.tsv` | Figure1 |
| `flybase_scr_genes_converted_to_old_version.tsv` | `0fa0fcaf05444f5257b64bf33b5ae31a` | 23551 | `data/inputs/curated_repo/tables/flybase_scr_genes_converted_to_old_version.tsv` | Figure1 |
| `cv_folds_reference.tsv` | `08a712e7499053b1b7df89ce9c4c698d` | 59990 | `release/SCR_insects_paper/1_input_data/computed_unpacked/cv_folds_reference/folds.tsv` | Figure1 |
| `cv_heldout_probs_V06.tsv` | `44c7c13230e20b98bdff15e0bdae1f71` | 549996 | `release/SCR_insects_paper/results/3_readthrough_prediction/cross_validation/heldout_probs.tsv` | Figure1 |
| `metagene_ribo_UTR5_coverage_by_replicate_all.tsv` | `a721255c6ea75cdeea39c8b4f7bb15d1` | 4149 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/ribo_UTR5_coverage_by_replicate_all.tsv` | Figure1 |
| `metagene_ribo_CDS_coverage_by_replicate_all.tsv` | `e4f5d8a796fe8f351dd5f88b45a8f29c` | 2619 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/ribo_CDS_coverage_by_replicate_all.tsv` | Figure1 |
| `metagene_ribo_UTR3_first_coverage_by_replicate_all.tsv` | `f0c724410e51c4ce9a02eb52b31ff45c` | 2751 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/ribo_UTR3_first_coverage_by_replicate_all.tsv` | Figure1 |
| `metagene_ribo_UTR3_last_coverage_by_replicate_all.tsv` | `5b5f5977d21d701ebbfbacb13b60c78d` | 1815 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/ribo_UTR3_last_coverage_by_replicate_all.tsv` | Figure1 |
| `metagene_ribo_region_after_stop_by_replicate_all.tsv` | `1e5ef9f2c19f2d69a2791d62e6befbba` | 2802 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/ribo_region_after_stop_by_replicate_all.tsv` | Figure1 |
| `metagene_group_sizes.tsv` | `2ccbb9a22511984f9d616ac5c166a5da` | 492 | `release/SCR_insects_paper/1_input_data/computed_unpacked/fig1F_metagene_aggregate_SELML/group_sizes.tsv` | Figure1 |
| `gene_symbols_org.Dm.eg.db_3.21.0.tsv` | `b8ed629bbf7ac17226e62d03e9365cd2` | 261173 | `results/portable/gene_symbols_org.Dm.eg.db_3.21.0.tsv` | Figure1 |
| `fig4_peptides_all_rows.tsv` | `db585d6ba9716a5f5fc4c601f696aeee` | 199595603 | `results/portable/fig4_peptides_all_rows.tsv` | Figure4 |
| `fig4_peptides_stop_codon_rows.tsv` | `2bcfc95092326080fdcfa9b2ed7759f2` | 41271 | `results/portable/fig4_peptides_stop_codon_rows.tsv` | Figure4 FigureS47 |
| `amino_acids.tsv` | `d44b5b57dc6e37874d9dc901465b63ae` | 1258 | `data/inputs/figures/amino_acids.tsv` | Figure4 FigureS47 |
| `fig5_ribo_FPKM_per_sample.tsv` | `9ed46587680dbe2404920a227437ed65` | 281052325 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/up_inputs/slenoproteins_featurecounts_gene_counts_one_transcript_per_gene_appis_ribo_FPKM_with_filtering.tsv` | Figure5 |
| `fig5_ribo_per_sample_extension_metrics_plastid.tsv` | `bae5d7cf21397637f73ab4972709beec` | 122498133 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/up_inputs/FPKM_not_log_ribo_plastid.tsv` | Figure5 |
| `metadata_table_percentage_mapped_reads.tsv` | `0877ee894e4aff8f4fbfdb568489ca1f` | 18117 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/up_inputs/metadata_table_percentage_mapped_reads.tsv` | Figure5 |
| `category_genes_Jungreis2016.tsv` | `cde54ee698d937c6cbf4eef9c4c1fcee` | 1952988 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/up_inputs/category_genes_Jungreis2016.tsv` | Figure5 |
| `non_counts_info_about_genes.tsv` | `804965b0a7eda9b69edd5551017e6ee9` | 1689656 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/up_inputs/non_counts_info_about_genes.tsv` | Figure5 |
| `ribo_counts_CDS_extension_featurecounts.tsv` | `2654631f58bc10ef67f8c3ab462427a5` | 7225452 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/in/all_gene_counts_CDS_feature_counts_with.selenoproteins_with_Chen.tsv` | Figure5 |
| `rna_counts_CDS_extension_featurecounts.tsv` | `a07f96932feb5ba0badad0274fe08d55` | 3383663 | `release/SCR_insects_paper/1_input_data/computed_unpacked/figure5_inputs/rna_counts_main_second.tsv` | Figure5 |
| `TE_with_SCR_reference_UTR_lengths.tsv` | `29de3f173e47d2f640375c991c97894e` | 6321304 | `data/inputs/scr-fig4/input/TE_with_SCR.tsv` | Figure5 |
| `gene_names_fig5_org.Dm.eg.db_3.21.0.tsv` | `fe41c1257f19365b852ecb9f968ffe6c` | 234310 | `results/portable/gene_names_fig5_org.Dm.eg.db_3.21.0.tsv` | Figure5 |
| `3_methods_genes.csv` | `d35fc57b56836d3b952ca32818f2d7e0` | 1366 | `data/inputs/scr-fig4/input/3_methods_genes.csv` | Figure5 |
| `screen_asrun_DGM_codon_rt_analysis.tsv` | `89b7b9f1fd846a7b20dcf18bed509b40` | 2812630 | `data/inputs/scr-fig4/input/codon_rt_analysis_DGM.tsv` | Figure5 |
| `info_about_library.tsv` | `191781d18633f6aafed97af8dee2a0ba` | 5150727 | `data/inputs/scr-fig4/input/info_about_library.tsv` | Figure5 |
| `fig5_candidate_genes.tsv` | `94ab4361d8862e2b0db7ebca03d2125d` | 113993 | `results/versions/V06_unique_without_Chen/tables/fig5_two_block/fig5_candidate_genes.tsv` | Figure5 |
| `fig5_background_model_per_sample.tsv` | `4699216e456f392c3433f1300987c017` | 10543843 | `results/versions/V06_unique_without_Chen/tables/fig5_two_block/fig5_background_model_per_sample.tsv` | Figure5 |
| `fig5_two_block_GO_terms.tsv` | `84c638d3b37d1aa788dbc343eddc45b8` | 2836 | `results/versions/V06_unique_without_Chen/tables/fig5_two_block/fig5_two_block_GO_terms.tsv` | Figure5 |
| `fig5_genes_of_interest.tsv` | `41ca700bdaeb356562d8ca862309e662` | 782 | `config/figure5_layout/genes_of_interest_v1.tsv` | Figure5 |
| `screen_T9_raw_counts.tsv` | `61bcbc9bbe3d8dd7453a9a7539476c9d` | 5756184 | `release/SCR_insects_paper/1_input_data/metadata/T9_inputs.tsv` | Figure3 FigureS35 |
| `screen_T9_published_statistics.tsv` | `4fb7a4d4560777d875c2bffa977478e3` | 1787010 | `release/SCR_insects_paper/1_input_data/metadata/T9_published_statistics.tsv` | Figure3 |
| `screen_T7_curation.tsv` | `3dcc16575dd116f8ff1e96289d9f75ce` | 7645 | `release/SCR_insects_paper/1_input_data/metadata/T7_curation.tsv` | Figure3 |
| `luciferase_T12.tsv` | `085a13f039a75ae688edab1b13399ac8` | 21850 | `release/SCR_insects_paper/1_input_data/metadata/T12.tsv` | Figure3 Figure6 FigureS38_S39_S42 FigureS44 FigureS45 FigureS49 |
| `screen_gene_symbols.tsv` | `e4f128b61a7fb6282d2ce4ebffda7b74` | 14616 | `release/SCR_insects_paper/1_input_data/metadata/screen_gene_symbols.tsv` | Figure3 FigureS35 FigureS36 FigureS40_S41 |
| `luciferase_constructs.tsv` | `33870079298cf874f3245dd7441d69dc` | 447 | `config/fig3_screen_luciferase/luciferase_constructs.tsv` | Figure3 |
| `s27_s28_confidence.tsv` | `ce7afd0c3b778b1acdb3ed4333d30057` | 1470 | `config/suppl_wetlab/s27_s28_confidence.tsv` | FigureS40_S41 |
| `screen_T9_published.tsv` | `751200e45b8921e5a8dd37e00c6c1992` | 11099180 | `results/figures/fig3_screen_luciferase/data/T9_screen.tsv` | Figure3 FigureS35 FigureS36 FigureS40_S41 |
| `HEK_vs_S2_per_replicate.csv` | `164286e905e1e100db44d0515fb109aa` | 14339 | `data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv` | Figure6 |
| `fig6A_wells.tsv` | `cf4d3048f607a5fa6b16678a4203b8e4` | 8530 | `results/figures/figure4_boosting/panelA_wells.tsv` | FigureS49 |

Two files are not raw copies of an input but derived tables, documented here:
- `gene_symbols_org.Dm.eg.db_3.21.0.tsv`: gene symbol of every gene of the transcript-gene table, from the Bioconductor
  annotation package org.Dm.eg.db 3.21.0 (`workflow/portable/make_gene_symbols.R`, same call as the production step
  `3_score_candidates.R`). Lets the notebooks run without installing org.Dm.eg.db.
- `cv_heldout_probs_V06.tsv`: the held-out probabilities of the 5 x 5 cross-validation (release step 3.1). The Figure 1
  notebook can recompute it (optional chunk, ~25 min); by default it reads this file.

The integrity of the compressed copies themselves is checked by `00_setup.Rmd` against `../CHECKSUMS.md5`.
