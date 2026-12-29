# What can be reproduced, and what was tested

**Short version.** From the shipped data you can recompute the gene list, the scores, the tiers and most figures.
The step from raw reads was tested for one library only, and two results made by collaborators cannot be regenerated.
**All tests so far were done on the authors' own server. Nobody has yet reproduced the results on another computer.**

## Five levels

The level says from which data a result can be recomputed. `SCR_insects_paper/PAPER_MAP.tsv` gives the level and the
check for each figure, table and main number.

| Level | Starts from | Results | Status |
|---|---|---|---|
| **A** | raw reads | none | trimming and alignment commands are documented in `SCR_insects_paper/0_upstream_processing/`. One library was rebuilt from its raw reads (Patraquim2020 early_polysome_T): the P-site counts are identical to the published ones at every nucleotide. For a second one (Dunn2013 ribo_s2_150_rep1), alignment of the mapped reads, P-site offsets and gene counts were identical to the authors' files. The other libraries were not re-run. |
| **B** | counts per library, raw assay readings | Ribo-seq features, classifiers, scores, tiers; reporter screen; luciferase; RT-qPCR | rerun and compared on the authors' server |
| **C** | processed tables | most figures: Figures 1B-E, 2, 4, 5 and most supplementary figures | rerun and compared on the authors' server |
| **D** | the result itself, shipped as data | Figure 1F, profiles by read length (S2), peptide identification | drawn from the shipped data; the result itself is not recomputed |
| **E** | an image or a typed-in table | drawings (Figures 1A, 3A, 3D), Figure 3 page, western blot (Figure 6D), S1, S14-S16, S33, S34, S51, Tables T1, T6, T8-T11 | copied, not computed. The data of Figure 3E-J are recomputed as a check |

## What was tested

All tests: December 2026, authors' server, Linux, R 4.5.1, the R library of the project. "Identical" means that the
output was compared with the authors' final result. The tables and the pages of Figures 1, 2, 4, 5 and of the
supplementary figures were compared using output of the previous version of the pipeline. The current version was then run
twice, and the two runs were compared with each other (29 December, first rows of the table).

| Test | Result |
|---|---|
| Whole pipeline, as an outside reader (29 December): code from GitHub, data from Zenodo, no personal settings, `run_all.sh 4` | finished without error, 100 min on a busy server; 2,377 genes; tiers 295, 704, 946 and 432; all 58 paper figures produced |
| The same run compared with the run of 28 December | the numbers behind the figures are identical. Of the 57 page images, 48 are identical; the other 9 differ because Arial was not available, and contain the same text |
| The seven step notebooks of `SCR_insects_paper/`, on the finished results (29 December) | all 7 run. Notebooks 5 and 7 had stopped with an error because of old figure numbers; corrected |
| Whole pipeline from a fresh copy of the code (23 December, an earlier version) | finished without error, 57 min, 4 cores |
| Whole pipeline, current version (28 December, steps 5-8 rerun on the results of steps 2-4 of the same day) | finished without error, 4 cores; all 58 paper figures produced |
| One Ribo-seq library from raw reads to P-site counts (29 December; `0_upstream_processing/`) | 27,474 + 2,247 regions identical at every nucleotide |
| All 24 figure notebooks | 24 of 24 agree with the paper's numbers |
| Notebook with a deliberately changed reference value | stops with an error, as it should |
| Supplementary tables (29 December) | T1-T15, T17 and T18 agree with the authors' final tables in every cell (numbers compared with a relative tolerance of 0.0001). T16 is not in this release |
| Figures 1, 2, 4 | pages identical |
| Figure 5 | 10 of 10 tables and the page identical |
| Figure 6A-C | 7 of 7 tables and the page identical |
| Figure 3E-J | data equal; largest relative difference 0.000004 |
| Supplementary figures that are computed and complete | pages identical (0 pixels differ at 80 dots per inch); S48: tables identical, a few labels sit in another place than in the paper |
| Checksums of the shipped data | all files correct |
| `download_data.sh` | download from the public Zenodo record into an empty folder (29 December): all 13 files correct, about 4 minutes. With local files: complete, missing, damaged and changed files |

## What was not tested

- any computer other than the authors' server;
- installing the R and Python packages from the lists in this release;
- Windows and macOS;
- starting from raw or aligned reads (BAM files) for all libraries: only one library was tested.

## What cannot be regenerated from this release

| Result in the paper | Why |
|---|---|
| False discovery proportions of the readthrough peptides from entrapment sequences | the scripts and tables of our collaborators are not available |
| Search for stop codon variants in 48 RNA-seq samples and in DEST | the scripts and variant calls of our collaborators are not available |

These two results are given only in the paper (the first one also in Supplementary Table T16). This is final, not a pending item.

## Known small differences

- **NumPy and SciPy versions.** With newer versions than 1.22.3 and 1.8.0 the neural network changes slightly (accuracy
  and precision by less than 0.5 percentage points). The genes, scores and tiers stayed the same.
- **Fonts.** Without Arial another font is used. The data do not change.
- **Panel letters of Figure 2.** The release output uses an earlier order. `PAPER_MAP.tsv` translates the letters.
- **Table T5.** 54 p or FDR values differ from the paper's table in the fifth significant figure or later.

## Check your own run

1. `bash download_data.sh --check` checks the input data.
2. `run_all.sh` checks after each step that all expected files exist. It does not compare the numbers.
3. The notebooks in `SCR_figures_RStudio/` compare the numbers with those of the paper.
4. Main numbers to look for: 2,377 genes; tiers 1 to 4 with 295, 704, 946 and 432 genes.
