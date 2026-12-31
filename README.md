# Regulatory landscape of widespread stop codon readthrough in *Drosophila*: code and data

Stop codon readthrough (SCR) means that a ribosome reads past a stop codon and makes a longer protein. This release
holds the code and the processed data behind the figures, the supplementary tables and the numbers of the paper.

The input data are on Zenodo: [10.5281/zenodo.25559985](https://doi.org/10.5281/zenodo.25559985). Data that are not included are
listed in [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md#4-data-that-are-not-available-here).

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
| **Choose it to** | see how a figure is made | see how genes are found and scored |
| **Folder** | `SCR_figures_RStudio/` | `SCR_insects_paper/` |
| **Computer** | R 4.5 and RStudio; tested on Linux only | Linux |
| **Data** | included | downloaded with one command (0.7 GB) |
| **Time** | minutes per figure | 1 to 2 hours, plus the installation |

Not sure? Take route A.

## Route A: redraw a figure

1. **Get the files.** On the GitHub page, click the green button **Code**, then **Download ZIP**. Unzip the file.
2. **Install** [R 4.5](https://cran.r-project.org) and [RStudio Desktop](https://posit.co/download/rstudio-desktop/).
3. **Open the project.** In the folder `SCR_figures_RStudio`, double-click `SCR_figures_RStudio.Rproj`.
4. **Install the R packages, only once.** In RStudio, open `00_setup.Rmd`. Do not click Knit. Click the green triangle of each grey box, from top
   to bottom, and follow the text. This takes 10 to 30 minutes.
5. **Make a figure.** Open `Figure6.Rmd` (the quickest one) and click **Knit**.

**Did it work?** A report opens. Its summary of the checks, near the end, compares your numbers with those of the paper: every line should say
`identical` or `equal (tolerance)`. If there is an error instead, see
["If a check fails"](SCR_figures_RStudio/README.md#if-a-check-fails).

The other figures work in the same way: see the [list of notebooks](SCR_figures_RStudio/README.md). To only look at the finished
reports, open a file in `SCR_figures_RStudio/reports/` in your web browser.

## Route B: rerun the analysis

Copy the commands into a Linux terminal, one block at a time. You need [R 4.5](https://cran.r-project.org) and
[conda](https://conda-forge.org/download/). Do points A to D only once.

**A. Get the code.**

```bash
git clone https://github.com/mariottigenomicslab/SCR_in_insects.git
cd SCR_in_insects
```

**B. Install the programs.** The first command is for Ubuntu and needs administrator rights. The next two install Python and RNAfold.

```bash
sudo apt install git curl ghostscript pdftk poppler-utils inkscape pandoc \
  build-essential gfortran cmake libcurl4-openssl-dev libssl-dev libxml2-dev \
  libicu-dev libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev zlib1g-dev libblas-dev liblapack-dev libglpk-dev
conda env create -f SCR_insects_paper/config/python_route_b.yml
conda activate scr
```

If you use micromamba instead of conda, type `micromamba` in place of `conda` in all commands.

**C. Install the R packages.** They go into their own folder and do not change your other R packages. This can take an hour.

```bash
mkdir -p SCR_insects_paper/R_library
export R_LIBS_USER="$PWD/SCR_insects_paper/R_library"
cd SCR_insects_paper
Rscript --vanilla -e 'install.packages("renv", repos = "https://cloud.r-project.org")'
Rscript --vanilla -e 'renv::restore(library = Sys.getenv("R_LIBS_USER"), prompt = FALSE)'
cd ..
```

**D. Download the data.** The script also checks the files and puts them in place.

```bash
bash download_data.sh
```

**E. Run the analysis.** The number is how many processor cores to use.

```bash
cd SCR_insects_paper
bash run_all.sh 4
```

**Did it work?** The last line says `done; results in ...`. Then check two numbers:

```bash
ls results/7_figures/paper/*.pdf | wc -l        # 58 files: the 57 figures of the paper + S52 (extra analysis)
tail -n +2 results/8_tables/T13.tsv | wc -l     # 2377 genes
```

The figures are in `results/7_figures/paper/`, the tables in `results/8_tables/`.

**In a new terminal**, type this to start or continue the analysis (change the first line to your folder):

```bash
cd /path/to/SCR_in_insects
conda activate scr
export R_LIBS_USER="$PWD/SCR_insects_paper/R_library"
cd SCR_insects_paper
bash run_all.sh 4
```

### If something goes wrong

| What you see | What to do |
|---|---|
| The run was interrupted | Start it again, as shown above for a new terminal. Finished steps are skipped. |
| `STOP: step ... is not complete` | The step was cut short. Rename the folder named in the message, then start again. The whole step is repeated (up to 30 minutes); the other finished steps are skipped. |
| `MISSING: ...` and `STOP: install the programs listed above` | Install the programs in the list (point B), then start again. |
| `libglpk.so.40: cannot open shared object file` (in point C) | Type `sudo apt install libglpk-dev`, then repeat point C. |
| `STOP: ... computed_unpacked exists but was not checked completely` | Delete the folder `SCR_insects_paper/1_input_data/computed_unpacked`, then start again. |
| `FAILED: see ... .log` | Open that file. The last lines tell what is missing. |
| `there is no package called ...` (in a `.log` file) | Start again as shown above for a new terminal. If it does not help, repeat point C. |
| `STOP: ... has no Python module` or `STOP: RNAfold (ViennaRNA) not found` | Type `conda activate scr`, then start again. |
| The text in the figures looks a little different | The font Arial is not installed. The data are the same. |

**What was tested.** The analysis was run from the public files on the authors' server. The R and Python installations of points B and C
were tested there into an empty folder. The analysis was also run on a second computer (Ubuntu 26.04, 16 cores, 30 GB of memory): it gave the same
tables as the paper, and all figure notebooks of route A passed their checks. There the programs were installed without administrator rights, so the `apt` command of point B
itself has not been tested on a new computer.

## Where is what?

| Path | Content |
|---|---|
| `SCR_figures_RStudio/` | route A: one notebook per figure, with its data and the expected numbers |
| `SCR_insects_paper/` | route B: the analysis in numbered steps |
| `SCR_insects_paper/PAPER_MAP.tsv` | for every figure, table and main number: script, input, output and check |
| `SCR_insects_paper/docs/GLOSSARY.md` | the technical words in plain language |
| `download_data.sh` | gets and checks the input data of route B |
| `DATA_AVAILABILITY.md`, `data_manifest.tsv` | where all data come from |
| `THIRD_PARTY.md` | data and images of others |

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
