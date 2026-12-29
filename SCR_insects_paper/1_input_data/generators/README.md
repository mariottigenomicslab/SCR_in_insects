# Generators of the computed inputs

The release ships 13 inputs as ready-made data (`../computed/*.tar.gz`, used by default). They are the results of
long computations, or of computations that need files that cannot be shipped (the aligned Ribo-seq BAM files). This
folder holds the scripts that make them. Use it to check the shipped data, or to rebuild an input from scratch.

```
bash 1_input_data/generators/make_computed_inputs.sh <group> <new_output_folder>
```

The script rebuilds one group into a new folder and compares every file with the included copy
(`<new_output_folder>/COMPARISON.tsv`). To use a rebuilt input in the analysis, point the matching variable in
`config/paths.sh` or `config/paths.R` to it.

| Group (archive) | What it is | Generator | Needs | Checked? |
|---|---|---|---|---|
| `riboseq_unique_counts` (424 MB) | per-library P-site counts (all genes, ultrastop genes), unique library sizes, stop-spanning reads; 76 libraries, uniquely mapped reads | release step 2, parts 2.1-2.3 (`run_step2.sh --from-bams`) | the BAM files + Python with plastid (`config/local.env`); several hours | not made again |
| `score_components` (0.6 MB) | genes whose stop codon is changed into a sense codon, codon usage GC3/CAI, reporter-screen hits | `score_components/c04_stop_variants.R`, `c09_codon_usage.R`, `c18_screening_hits.R` | the authors' VCF of stop-codon variants, sequence table and the screen results of step 5 | two of three files identical; in the third, the same 27 elements with tiny differences in the FDR values |
| `cv_folds_reference` (20 kB) | the fixed 5 x 5 cross-validation folds of the 963 labelled genes (random, seeded) | `cv_folds_reference/make_reference_folds.R` | the model inputs the folds were made from (not included) | **identical** |
| `with_GSE99920` (7 MB) | the same analysis with the GSE99920 libraries kept (76 instead of 67): held-out predictions, folds, catalogue, model inputs (Suppl. Fig. S3, Table T2 second block) | release steps 2-3 with `SCR_EXCLUDED_PROJECT=none` | the `riboseq_unique_counts` group; ~25 min on 4 cores | catalogue, folds and model inputs identical; the file of held-out predictions differs |
| `fig1F_metagene_aggregate` (8 kB) | average footprint profiles around the stop codons for Fig. 1F | script not included | the BAM files | older version, not used |
| `fig4_proteomics_cache` (49 MB) | per-gene extract of the 1.5 GB proteomics peptide table used by Fig. 4 and Suppl. Figs S46, S47 | `7_figures/main/fig4_panels.R` run without `FIG4_PEPTIDE_CACHE` (it then reads the peptide table and saves `fig4_final_data.rds`) | the peptide table (step 5 proteomics) | not made again |

The scripts of `score_components` and `cv_folds_reference` need files that are not in this release.

## figure5_calls (per-sample readthrough calls behind Figure 5)

    bash 1_input_data/generators/figure5_calls/run.sh <new_output_folder>     # needs steps 2 and 3; ~11 min, < 2 GB RAM

This makes the calls again from the Ribo-seq counts and compares them with the included files. In our test they were the same.
