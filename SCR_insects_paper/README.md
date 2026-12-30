# Route B: rerun the analysis

This folder holds the code that makes the figures, tables and numbers of the paper
*Regulatory landscape of widespread stop codon readthrough in Drosophila* (bioRxiv, doi 10.64898/2026.06.10.731275).

- **Looking for one figure, table or number?** `PAPER_MAP.tsv` names the script that makes it.
- **Do not know a word?** See the [glossary](docs/GLOSSARY.md).
- **What was tested?** See [`REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## The steps

[![Steps 0 to 8 with the input files, the analysis and the result files of each step](../docs/images/steps_and_files.png)](../docs/images/steps_and_files.png)

| Step | Folder | Question | Result |
|---|---|---|---|
| 0 | `0_upstream_processing/` | How were the inputs made? Reads, annotation, conservation, RNA structures, protein database (optional) | the input files of step 1 |
| 1 | `1_input_data/` | Which data go in? | the downloaded files |
| 2 | `2_riboseq_processing/` | Where are the ribosomes on each gene? | 32 features per gene |
| 3 | `3_readthrough_prediction/` | Which genes show readthrough? | **Table T13**: candidate genes with score and tier |
| 4 | `4_readthrough_score/` | How reliable is each tier? | **Table T15** |
| 5 | `5_experiments/` | What do our experiments show? | Figures 3 and 6, S35-S45, S47, S49, S51 |
| 6 | `6_robustness_analyses/` | Do the results hold if we change the analysis? | Figures S3, S5-S7, S9, S10 |
| 7 | `7_figures/` | | Figures 1, 2, 4, 5 and the other supplementary figures |
| 8 | `8_tables/` | | all supplementary tables except T16, also as one Excel file |

**Where the files are:**

| In the drawing | Folder (in `SCR_insects_paper/`) |
|---|---|
| Zenodo download, `*.tar.gz` | `1_input_data/computed/`, unpacked in `1_input_data/computed_unpacked/` |
| Zenodo download, other files | `1_input_data/source/` (from `author_inputs_source.tar.gz`) |
| In this repository | `1_input_data/metadata/` |
| P-site offsets | `0_upstream_processing/riboseq_reads/p_offsets/` |
| Result files | `results/<step>/` |

## The analysis in one paragraph

We use **uniquely mapped reads** from **67 Ribo-seq libraries** in 8 public datasets. We removed four libraries that
had been deposited twice and the nine libraries of the RNase T1 dataset GSE99920. For each gene we compute 32
features that describe the ribosome footprints on the coding sequence (CDS) and after the stop codon. Three
classifiers (gradient boosting, logistic regression and a neural network) learn to tell known readthrough genes from
"ultrastop" genes, which end with two stop codons close together. Weights in the training correct for the different expression
of the two groups. Every gene called by at least one classifier receives an evidence
score from 0 to 15, which combines Ribo-seq, conservation and codon usage. Genes are then grouped into tiers by score
(tier 1 ≥ 12, tier 2 ≥ 9, tier 3 ≥ 6, tier 4 below 6). New candidates need a minimum CDS footprint density of 10⁻³.

## How to run

Installation, download and run: follow [route B in the main README](../README.md#route-b-rerun-the-analysis).

**Run one step only.** Use the `run_*.sh` script in the folder of the step. In the folder `SCR_insects_paper/`, for example step 3 with 4 processor cores:

```bash
bash 3_readthrough_prediction/run_step3.sh 4
```

A step needs the results of the steps before it. Nothing is overwritten: to repeat a step, first rename its
folder in `results/`, then run the script of that step (not `run_all.sh`).
Step 7 has four scripts: see [`7_figures/README.md`](7_figures/README.md). Step 4 has two R scripts:

```bash
Rscript --vanilla 4_readthrough_score/1_tier_precision_T5.R
Rscript --vanilla 4_readthrough_score/2_heldout_controls_T5T.R
```

**To read and understand a step, open its notebook** (`.html` file in the folder of the step). It explains the step and shows
the code and the main results. To make the notebook again after a run, for example for step 3:

```bash
Rscript --vanilla -e 'rmarkdown::render("3_readthrough_prediction/3_readthrough_prediction.Rmd")'
```

**Font.** The paper uses Arial. Without it, a similar font is used: the text looks slightly different, the data are the same.

**Per-sample readthrough calls (Figure 5)** are included as data (`1_input_data/computed/figure5_calls.tar.gz`). The code that makes them is
in `1_input_data/generators/figure5_calls/`.
