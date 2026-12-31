# What can be reproduced, and what was tested

**Short version.** From the shipped data you can recompute the gene list, the scores, the tiers and most figures.
The step from raw reads was tested for one Ribo-seq library of each data set only; the counts of the reporter screen were
recomputed from the public reads for all 10 samples. Two results cannot be regenerated.
**The whole pipeline (steps 2 to 8) was also run on a second computer. Its 17 supplementary tables agree with those of the paper, and all figure
notebooks passed their checks there. The images of the figure pages were compared on the authors' own server only.**

## Five levels

The level says from which data a result can be recomputed. `SCR_insects_paper/PAPER_MAP.tsv` gives the level and the
check for each figure, table and main number.

| Level | Starts from | Results | Status |
|---|---|---|---|
| **A** | raw reads | the counts of the reporter screen | one Ribo-seq library of each of the nine data sets was rebuilt from its raw reads, with identical counts (`SCR_insects_paper/0_upstream_processing/riboseq_reads/`); the other Ribo-seq libraries were not re-run. The counts of the reporter screen were rebuilt from the public ENA reads for all 10 samples, with the published count for every one of the 9,937 inserts (`SCR_insects_paper/0_upstream_processing/screen_library/`). |
| **B** | counts per library, raw assay readings | Ribo-seq features, classifiers, scores, tiers; reporter screen; luciferase; RT-qPCR | rerun and compared on the authors' server |
| **C** | processed tables | most figures: Figures 1B-E, 2, 4, 5 and most supplementary figures | rerun and compared on the authors' server |
| **D** | the result itself, shipped as data | Figure 1F, profiles by read length (S2), peptide identification | drawn from the shipped data; the result itself is not recomputed |
| **E** | an image or a typed-in table | drawings (Figures 1A, 3A, 3B, 3D), Figure 3 page, western blot (Figure 6D), S1, S14-S16, S33, S34, S51, Tables T1, T6, T8-T11 | copied, not computed. The data of Figure 3E-J are recomputed as a check |

## What was tested

Unless the table says otherwise, the tests were done in December 2026 on the authors' server (Linux, R 4.5.1). The tables and figure pages were compared with the paper using an
earlier version of the code. The current version was run twice, and the two runs were compared with each other.

| Test | Result |
|---|---|
| Whole pipeline as an outside reader: code from GitHub, data from Zenodo, `run_all.sh 4` | finished without error in 100 min; 2,377 genes; tiers 295, 704, 946 and 432; all 58 figure files (the 57 of the paper plus S52) |
| Whole pipeline on a second computer (30 December; Ubuntu 26.04, 16 cores, 30 GB of memory, R 4.5.1 from conda-forge), `run_all.sh 8` | finished in about 1 hour, plus about 20 min of installation, after missing programs were added (GLPK, pdftk, inkscape); 58 figures; 2,377 genes; tiers 295, 704, 946 and 432 |
| Supplementary tables made on the second computer, compared with the final tables of the paper | T1-T15, T17 and T18: all 911,000 cells agree. Only the fitted P and FDR values of the reporter screen (T5) differ, by at most 0.00003 (relative); no FDR value crosses the limit of 0.1 |
| Figure notebooks (route A) on the second computer, with `render_all.R` | 25 of 25 pass |
| The run on the authors' server compared with the run of the day before | same numbers. Of 57 page images, 48 are identical and 9 differ only in the font |
| The seven step notebooks of `SCR_insects_paper/` | all 7 run |
| One Ribo-seq library from raw reads to P-site counts (`0_upstream_processing/riboseq_reads/`) | 27,474 + 2,247 regions identical at every nucleotide |
| Reporter-screen counts from the public ENA reads (31 December, second computer): complete DiMSum 1.3 run, stages 1-5, unmodified `run_dimsum.sh`, environment from `dimsum.yml` (cutadapt 2.8), VSEARCH 2.15.2, 3 cores, 60 min | all 9,937 inserts have the same count as `T9_inputs.tsv.gz` in all 10 samples; no insert missing or extra |
| All 24 figure notebooks | 24 of 24 agree with the paper's numbers |
| Supplementary tables (29 December) | T1-T15, T17 and T18 agree with the authors' final tables in every cell (numbers compared with a relative tolerance of 0.0001). T16 is not in this release |
| Figures 1, 2, 4 | pages identical |
| Figure 5 | 10 of 10 tables and the page identical |
| Figure 6A-C | 7 of 7 tables and the page identical |
| Figure 3E-J | data equal; largest relative difference 0.000004 |
| Supplementary figures that are computed and complete | pages identical (0 pixels differ at 80 dots per inch); S48: tables identical, a few labels sit in another place than in the paper |
| Installation of the R packages of route B (`renv.lock`) into an empty library | all 197 packages installed without error in 12 min; the 57 packages used by the scripts have exactly the versions of the paper |
| Step 8 and one figure notebook run with only that new library | the 19 supplementary tables are identical to the reference; the notebook's checks pass |
| Installation of the Python packages of route B (`config/python_route_b.yml`) | installed; numpy 1.22.3, scipy 1.8.0, pandas 1.4.1 and RNAfold work |
| Checksums of the shipped data | all files correct |
| `download_data.sh` | download from the public Zenodo record into an empty folder (29 December): all 13 files correct, about 4 minutes. With local files: complete, missing, damaged and changed files |

## What was not tested

- the images of the figure pages on a computer other than the authors' server;
- the `apt` command of the README on a new computer: on the second computer the programs were installed in another way, without administrator rights;
- the **Knit** button of RStudio on another computer: there the notebooks were run from the terminal;
- Windows and macOS;
- starting from raw or aligned reads (BAM files) for all Ribo-seq libraries: only one library of each data set was tested (the
  reporter screen, by contrast, was recounted from raw reads for all 10 samples);
- on the second computer: the Ribo-seq raw-read step, the annotation, the metagene profiles, the complete UCSC alignments, the
  proteomics database and the library design were not run, and the search for stop codon mutations was run for one sample
  (`Brain_wDah_1`) only, not for all 48.

## What cannot be regenerated from this release

| Result in the paper | Why |
|---|---|
| False discovery proportions of the readthrough peptides from entrapment sequences | the script is available (`0_upstream_processing/proteomics_database/entrapment_fdp.py`), but the tables of accepted peptides are not included |

This result is given only in the paper (also in Supplementary Table T16). This is final, not a pending item.

The search for stop codon mutations (`0_upstream_processing/stop_codon_mutations/`) starts from public data. Its last step (the tables) was checked with the
mutations found in the 48 samples and gives the numbers of the paper. The complete run with all 48 samples was not repeated with this script.

## Known small differences

- **NumPy and SciPy versions.** With newer versions than 1.22.3 and 1.8.0 the neural network changes slightly (accuracy
  and precision by less than 0.5 percentage points). The genes, scores and tiers stayed the same.
- **Fonts.** Without Arial another font is used. The data do not change.
- **Panel letters of Figure 2.** The notebook `Figure2.Rmd` uses the letters of the paper. The output of route B uses an earlier order;
  `PAPER_MAP.tsv` translates the letters.
- **Table T5.** 54 p or FDR values differ from the paper's table in the fifth significant figure or later.

## Check your own run

1. `bash download_data.sh --check` checks the input data.
2. `run_all.sh` checks after each step that all expected files exist. It does not compare the numbers.
3. The notebooks in `SCR_figures_RStudio/` compare the numbers with those of the paper.
4. Main numbers to look for: 2,377 genes; tiers 1 to 4 with 295, 704, 946 and 432 genes.
