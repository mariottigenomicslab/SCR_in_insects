# Regulatory landscape of widespread stop codon readthrough in *Drosophila*: code and data

Stop codon readthrough (SCR) means that a ribosome reads past a stop codon and makes a longer protein. This release
holds the code and the processed data behind the figures, the supplementary tables and the numbers of the paper.

The input data are on Zenodo: [10.5281/zenodo.25559985](https://doi.org/10.5281/zenodo.25559985). What was tested, and what
cannot be reproduced, is listed in [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md).

## The analysis: steps, input files and result files

Read each row from left to right: the files that go in, what is done, the files that come out. The numbers are the step
numbers of the folders in `SCR_insects_paper/`. The colour of an input file shows where it comes from.

[![Table-like drawing of steps 0 to 8 with the input files, the analysis and the result files of each step](docs/images/steps_and_files.png)](docs/images/steps_and_files.png)

The drawing shows the main files. Every input file is listed in [`data_manifest.tsv`](data_manifest.tsv). Some file names
keep earlier table numbers; the drawing gives the table number of the paper in brackets.

**How a readthrough gene is found (steps 2 and 3).** Most ribosomes stop at the stop codon. When some read through it, their
footprints lie after it, in the extension. For each gene, the ribosome positions of 67 libraries are averaged and described with
32 numbers (features). Three classifiers learn from known readthrough genes and from "ultrastop" genes, which end with two
stop codons close together. They then judge every gene. Each candidate gets a score from 0 to 15; tier 1 has the strongest evidence.
Technical words are explained in the [glossary](SCR_insects_paper/docs/GLOSSARY.md).

## What do you want to do?

| | Route A: redraw a figure | Route B: rerun the analysis |
|---|---|---|
| Folder | `SCR_figures_RStudio/` | `SCR_insects_paper/` |
| You learn | how each panel is made, step by step | how genes are found, scored and put in tiers |
| Starts from | processed tables (included) | ribosome footprint counts per library (download) |
| You need | R 4.5 and RStudio | Linux, R 4.5, Python 3.9 |
| Time on the authors' server | 6 minutes for all 24 notebooks, 5 at a time | about 1 hour, 4 cores |
| Disk space | 0.4 GB | 4 GB |

Not sure? Take route A.

## Route A: redraw a figure

1. Install R 4.5 and RStudio Desktop.
2. Open `SCR_figures_RStudio/SCR_figures_RStudio.Rproj`.
3. Run `00_setup.Rmd` once. It installs the packages and checks the data files.
4. Open a notebook, for example `Figure2.Rmd`, and run it from top to bottom.

Each notebook compares your numbers with those of the paper and stops if they differ.
Which notebook makes which figure: [`SCR_figures_RStudio/README.md`](SCR_figures_RStudio/README.md).

## Route B: rerun the analysis

1. Install the software (next section).
2. Get the input data and check them:

   ```bash
   bash download_data.sh                    # from Zenodo (0.7 GB)
   bash download_data.sh --from <folder>    # or from files you already have
   ```
3. Run all steps:

   ```bash
   cd SCR_insects_paper
   bash run_all.sh 4                        # 4 = number of CPU cores
   ```

The figures are then in `SCR_insects_paper/results/7_figures/paper/`, the tables in `results/8_tables/`.
If the run is interrupted, start the same command again: finished steps are skipped.

`run_all.sh` ends with an error as long as a figure of the paper is missing from the release. The message names the
missing figures; the other results are complete.

| Step | Time on the authors' server |
|---|---|
| 2. Ribo-seq features | 16 min |
| 3. classifiers and score | 10 min on 8 cores |
| 5. reporter screen, luciferase, Figures 3 and 6 | 3 min |
| 6. robustness analyses | 2 min |
| 7. figures | 15 min |
| 4 and 8. tier precision and tables | less than 2 min |

The server has an 8-core Intel i7-10700K processor and 125 GB of memory. The memory that is really needed was not measured.

## Software

| What | Version used | List |
|---|---|---|
| R | 4.5.1 | `renv.lock` in each of the two folders |
| Python (route B) | 3.9.18, NumPy 1.22.3, SciPy 1.8.0 | `SCR_insects_paper/config/python_plastid.yml` |
| Other programs (route B) | ghostscript, pdftk, poppler, inkscape, RNAfold (ViennaRNA), md5sum; pandoc for the notebooks (included in RStudio) | |
| Font | Arial | without it only the look of the text changes |

To install the R packages of route B: open R in `SCR_insects_paper/` and run `renv::restore()`. To tell the pipeline
which Python to use, copy `SCR_insects_paper/config/local.env.example` to `config/local.env` and edit it.
**These installation steps have not been tested on a new computer yet.** Windows and macOS have not been tested.

## Where is what?

| Path | Content |
|---|---|
| `SCR_figures_RStudio/` | route A: one notebook per figure, with its data and the expected numbers |
| `SCR_insects_paper/` | route B: the analysis in numbered steps |
| `SCR_insects_paper/PAPER_MAP.tsv` | for every figure, table and main number: script, input, output and check |
| `SCR_insects_paper/docs/GLOSSARY.md` | the technical words in plain language |
| `download_data.sh` | gets and checks the input data of route B |
| `DATA_AVAILABILITY.md`, `data_manifest.tsv` | where all data come from |
| `REPRODUCIBILITY.md` | what can be reproduced, what was tested, what cannot be reproduced |
| `THIRD_PARTY.md` | data and images of others |
| `verification/` | the authors' own comparisons |

Scripts and output folders use the figure numbers of the paper. Some data files keep earlier numbers in their names.

## Licence

- Code: MIT ([`LICENSE`](LICENSE)).
- Data made by the authors: Creative Commons Attribution 4.0 (CC BY 4.0).
- Data and images of others are **not** covered by these licences; their own terms apply
  ([`THIRD_PARTY.md`](THIRD_PARTY.md)).

## Citation

> Makarova N, Martín de la Fuente D, Stašuk M, Ortiga Martínez I, Poehls J, Jungreis I, Kellis M, Battistini F,
> Garrido Martín D, Toulis V, Marfany G, Lescure A, Toth-Petroczy A, Mariotti M. Regulatory landscape of widespread
> stop codon readthrough in *Drosophila*. bioRxiv (2026). doi 10.64898/2026.06.10.731275

Journal reference: will be added on publication. Data: 10.5281/zenodo.25559985. Please also cite the public datasets you use
(`data_manifest.tsv`).

## Contact

Please open an issue in this repository.
