# Stop codon readthrough in *Drosophila*: code for the revised paper

This folder holds all the code needed to regenerate the computational results of

> *Regulatory landscape of widespread stop codon readthrough in Drosophila* (revised version;
> bioRxiv doi 10.64898/2026.06.10.731275).

Every figure panel, supplementary table and number in the text that comes from a computation is made by one script here.
`PAPER_MAP.tsv` tells you which one.

> **Where the figures are:** after `run_all.sh`, `results/7_figures/paper/` holds every figure under its paper number
> (`7_figures/collect_paper_figures.sh`), and `results/8_tables/` every supplementary table.
> The per-gene SCR calls of Figure 5 are shipped data (`1_input_data/computed/figure5_calls.tar.gz`); the code that makes
> them is in `1_input_data/generators/figure5_calls/`.
>
> All inputs are read from `1_input_data/` (see `1_input_data/MANIFEST.tsv`); see `1_input_data/README.md` for how to
> download them from Zenodo. How each result was checked: each step's README and `../REPRODUCIBILITY.md`.

## What the analysis does, step by step

[![Steps 0 to 8 with the input files, the analysis and the result files of each step](../docs/images/steps_and_files.png)](../docs/images/steps_and_files.png)

**Where the files are:**

| In the drawing | Folder (in `SCR_insects_paper/`) |
|---|---|
| Zenodo download, `*.tar.gz` | `1_input_data/computed/`, unpacked in `1_input_data/computed_unpacked/` |
| Zenodo download, other files | `1_input_data/source/` (from `author_inputs_source.tar.gz`) |
| In this repository | `1_input_data/metadata/` |
| P-site offsets | `0_upstream_processing/p_offsets/` |
| Result files | `results/<step>/` |

| Step | Folder | Question | Main output |
|---|---|---|---|
| 0 | `0_upstream_processing/` | How were the BAM files made from raw reads? (documentation; one library re-run from raw reads) | trimming, alignment and counting commands; P-site offsets |
| 1 | `1_input_data/` | What data go in? (public Ribo-seq/RNA-seq, genome annotation, alignments) | download list, checksums |
| 2 | `2_riboseq_processing/` | Where are the ribosomes on each transcript? Reads → P-sites → per-gene features (uniquely mapped reads only) | per-gene feature tables |
| 3 | `3_readthrough_prediction/` | Which genes show readthrough? Three classifiers + the 0–15 evidence score | **Suppl. Table T13** (the atlas) |
| 4 | `4_readthrough_score/` | How reliable is each tier? | **Suppl. Table T15** |
| 5 | `5_experiments/` | Wet-lab data: reporter screen, dual-luciferase assays, RT-qPCR, proteomics | Figs 3 and 6, CARYY motif, Suppl. Figs S35–S45, S47, S49, S51 (S51 = authors' drawing) |
| 6 | `6_robustness_analyses/` | Robustness analyses (score components, training classes, dataset GSE99920) | Supplementary Figures S3, S5-S7, S9, S10; Table T2 second block |
| 7 | `7_figures/` | Main and supplementary figures | Figs 1, 2, 4, 5; Suppl. Figs |
| 8 | `8_tables/` | Supplementary tables T1–T15, T17 and T18 (T16 is given only in the paper), also as one Excel file | `Supplementary_Tables.xlsx` |

## The final analysis in one paragraph

We use **uniquely mapped reads** from **67 Ribo-seq libraries** in 8 public datasets. We removed four libraries that
had been deposited twice and the nine libraries of the RNase T1 dataset GSE99920. For each gene we compute 32
features that describe the ribosome footprints on the coding sequence (CDS) and after the stop codon. Three
classifiers learn the feature pattern of known (conserved) readthrough genes against "ultrastop" genes:
gradient boosting, logistic regression and a neural network. They are trained with weights that remove the
difference in expression between the two classes. Every gene called by at least one classifier receives an evidence
score from 0 to 15, which combines Ribo-seq, conservation and codon usage. Genes are then grouped into tiers by score
(tier 1 ≥ 12, tier 2 ≥ 9, tier 3 ≥ 6, tier 4 below 6). New candidates need a minimum CDS footprint density of 10⁻³.

## How to run

The notebooks also need pandoc. RStudio includes it; outside RStudio, install it. Step 5 needs `RNAfold` (ViennaRNA).

Requirements: R 4.5 with the packages and versions in `config/R_packages.tsv`, and Python 3 with plastid for step 2 (versions: `config/python_plastid.yml`; not yet tested on a fresh install). S16 also needs `pdftocairo` (poppler) and `inkscape`. Collecting the paper figures also needs `pdftk`, `pdftoppm` and Pillow (frameless, cropped PDFs).

```bash
cd SCR_insects_paper
bash run_all.sh 8          # 8 = CPU cores; runs every step whose inputs are present, never overwrites results
```
Or run one step at a time: each folder has a `run_*.sh` and a README with the time it takes.

**Notebooks (recommended for reading).** Each step has one R Markdown notebook that explains the step in plain language,
shows the full code of every script, runs the scripts (only the parts whose results are missing) and shows the key
results as tables and plots:

```bash
Rscript --vanilla -e 'rmarkdown::render("2_riboseq_processing/2_riboseq_processing.Rmd")'
Rscript --vanilla -e 'rmarkdown::render("3_readthrough_prediction/3_readthrough_prediction.Rmd", params = list(cores = 8))'
Rscript --vanilla -e 'rmarkdown::render("4_readthrough_score/4_readthrough_score.Rmd")'
Rscript --vanilla -e 'rmarkdown::render("5_experiments/5_experiments.Rmd")'
Rscript --vanilla -e 'rmarkdown::render("6_robustness_analyses/6_robustness_analyses.Rmd")'
Rscript --vanilla -e 'rmarkdown::render("7_figures/7_main_figures.Rmd")'
Rscript --vanilla -e 'rmarkdown::render("8_tables/8_supplementary_tables.Rmd")'
```
The HTML report appears next to the notebook. The notebooks run the same scripts as `run_all.sh`, so the results are
identical (checked: `../verification/verification_step2_V06.tsv`, 4/4 step-2 outputs, and
`../verification/verification_notebooks_step3_4_V06.tsv`, 20/20, all IDENTICAL to the working project's V06).
All results go to `results/` (not part of the repository).

## How we checked it

Each step was compared with the working project that produced the paper (`../verification/`). Step 3 reproduces the
tables of the earlier final analysis **identically** (22/22 outputs) and those of the final analysis **identically**
(19/19 outputs, from the per-gene features to Suppl. Table T13; `../verification/verification_step3_V06_run4.tsv`).
The analyses of step 6 equal the working project's outputs.


Pixel-identical pages of Figures 1-4 need the font Arial installed (`fc-match Arial`); otherwise a look-alike font is
used and only the text rendering differs (see `7_figures/README.md`).
## Words used

*SCR* = stop codon readthrough; *extension* = the peptide or sequence between the canonical stop and the next in-frame
stop; *conserved SCR gene* = readthrough known from evolutionary conservation (Jungreis et al. 2016); *ultrastop gene* =
a gene with a strong double stop codon, used as negative example; *tier* = evidence class (tier 1 strongest);
*held-out* = genes a model was not trained on.

More terms, in plain language: [`docs/GLOSSARY.md`](docs/GLOSSARY.md).
