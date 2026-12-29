# Generators of the computed inputs

The release ships 13 inputs as ready-made data (`../computed/*.tar.gz`, used by default). They are the results of
long computations, or of computations that need files that cannot be shipped (the aligned Ribo-seq BAM files). This
folder holds the scripts that make them. Use it to check the shipped data, or to rebuild an input from scratch.

```
bash 1_input_data/generators/make_computed_inputs.sh <group> <new_output_folder>
```

The script rebuilds one group into a new folder and compares every file byte-for-byte with the shipped copy
(`<new_output_folder>/COMPARISON.tsv`). To use a rebuilt input in the analysis, point the matching variable in
`config/paths.sh` or `config/paths.R` to it.

| Group (archive) | What it is | Generator | Needs | Check (2026-12-04) |
|---|---|---|---|---|
| `riboseq_unique_counts` (424 MB) | per-library P-site counts (all genes, ultrastop genes), unique library sizes, stop-spanning reads; 76 libraries, uniquely mapped reads | release step 2, parts 2.1-2.3 (`run_step2.sh --from-bams`) | the BAM files + Python with plastid (`config/local.env`); several hours | not rerun (BAMs) |
| `score_components` (0.6 MB) | genes whose stop codon is changed into a sense codon (C04), codon usage GC3/CAI (C09), reporter-screen hits (C18) | `score_components/c04_stop_variants.R`, `c09_codon_usage.R`, `c18_screening_hits.R` | the authors' VCF of stop-codon variants, sequence table and the T9 of step 5 | 2/3 identical with the former inputs; C18: same 27 elements, FDR values differ by <= 3e-5 (relative) because T9 is now recomputed |
| `cv_folds_reference` (20 kB) | the fixed 5 x 5 cross-validation folds of the 963 labelled genes (random, seeded) | `cv_folds_reference/make_reference_folds.R` | the model inputs the folds were made from (corrected processing, all alignments; working project) | **identical** |
| `with_GSE99920` (7 MB) | the same analysis with the GSE99920 libraries kept (76 instead of 67): held-out predictions, folds, catalogue, model inputs (Suppl. Fig. S3, Table T2 second block) | release steps 2-3 with `SCR_EXCLUDED_PROJECT=none` | the `riboseq_unique_counts` group; ~25 min on 4 cores | see below |
| `fig1F_metagene_aggregate` (8 kB) | average footprint profiles around the stop codons for Fig. 1F | working project `workflow/scripts/v06_c10_unique.sh` (BAM pass) + `c10_metagene.py aggregate` | the BAM files | not rerun; **provisional**: being recomputed on the catalogue's transcript set |
| `fig4_proteomics_cache` (49 MB) | per-gene extract of the 1.5 GB proteomics peptide table used by Fig. 4 and Suppl. Fig. S33 | `7_figures/main/fig4_panels.R` run without `FIG4_PEPTIDE_CACHE` (it then reads the peptide table and saves `fig4_final_data.rds`) | the peptide table (step 5 proteomics) | not rerun |

The score-component scripts are copies of the working project's `workflow/scripts/c04_stop_variants.R`,
`c09_codon_usage.R` and `c18_screening_hits.R`. The only change is that the output folder can be set (`GEN_OUT`).
They read their author inputs through the working project's `config/paths.R`, so the runner starts them from there.
`make_reference_folds.R` is an exact extract of the fold assignment in `workflow/scripts/v04_marco_ml.R`.

## figure5_calls (per-sample readthrough calls behind Figure 5)

    bash 1_input_data/generators/figure5_calls/run.sh <new_output_folder>     # needs steps 2 and 3; ~11 min, < 2 GB RAM

Rebuilds `computed_unpacked/figure5_calls/` from the shipped Ribo-seq counts and prints a comparison. Checked on 2026-12-28:
10 files identical; `background_per_cluster.tsv` differed only in `fig5_share_pct` (the old table held half the correct value;
no figure uses it). The archive was rebuilt that day with the corrected table.
