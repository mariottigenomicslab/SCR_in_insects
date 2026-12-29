# SCR figures in RStudio: re-make every panel of the paper yourself

This folder lets you recompute the figures of the paper *Stop codon readthrough in insects* (final analysis
V06_unique_without_Chen) panel by panel, in RStudio, on your own computer, without access to the authors' server. **Tested on Linux only** (R 4.5.1, on the
authors' server); Windows and macOS have not been tested.

Each figure has its own notebook (`Figure2.Rmd`, ...). In a notebook every step is a separate code chunk that you can
run, read, change and re-run: loading the data, filtering, calculations, statistics, the ggplot code, saving, and a
**check against the paper's numbers**. The text around the code explains the biology, where the data come from, what
the columns mean and how to read the result.

## Which notebook makes which figure

`Figure1.Rmd` to `Figure6.Rmd` make the main figures (panel D of Figure 6 is a blot image). Notebooks, folders and files
use the figure numbers of the paper (`S04` and `S08` are written with two digits).

| Figure in the paper | Notebook |
|---|---|
| **S4** | `FigureS04.Rmd` |
| **S8** | `FigureS08.Rmd` |
| **S11** | `FigureS11.Rmd` |
| **S13** | `FigureS13.Rmd` |
| **S17** | `FigureS17.Rmd` |
| **S18** | `FigureS18.Rmd` |
| **S19, S20** | `FigureS19_S20.Rmd` |
| **S21** | `FigureS21.Rmd` |
| **S35** | `FigureS35.Rmd` |
| **S36** | `FigureS36.Rmd` |
| **S38, S39, S42** | `FigureS38_S39_S42.Rmd` |
| **S40, S41** | `FigureS40_S41.Rmd` |
| **S44** | `FigureS44.Rmd` |
| **S45** | `FigureS45.Rmd` |
| **S47** | `FigureS47.Rmd` |
| **S48** | `FigureS48.Rmd` |
| **S49** | `FigureS49.Rmd` |
| **S52** | `FigureS52.Rmd` |

Run `Figure5.Rmd` before S11, S13, S48 and S52 (they use what it computes). The other supplementary figures have no notebook here;
the pipeline `SCR_insects_paper/` lists where each one is made (`config/paper_figures.tsv`).

## Quick start

1. Install R 4.5 and RStudio Desktop (details in `00_setup.Rmd`).
2. Unzip this folder anywhere.
3. Double-click `SCR_figures_RStudio.Rproj` to open the project in RStudio.
4. Open `00_setup.Rmd` and run it chunk by chunk (installs the packages once, checks that the data are intact).
5. Open `Figure2.Rmd` and run its chunks from top to bottom, or press **Knit** to make the whole HTML report.
6. Look at the section "Summary of all checks": every table should say `identical` or `equal (tolerance)`. The last chunk
   stops with an error if a table differs from the paper.

To run everything at once, in order, from the RStudio Terminal (or any shell with pandoc):

```
Rscript render_all.R            # one notebook after the other
Rscript render_all.R 3          # up to 3 at the same time (Linux; needs several GB of memory each)
Rscript render_all.R 1 Figure6  # only the named notebooks
```

It writes the reports to `output/reports/`, a PASS/FAIL list to `output/RENDER_SUMMARY.tsv`, and ends with an error if any
notebook fails. All notebooks together took about 6 minutes with 5 at a time on the authors' server.

Already-rendered reports are in `reports/` (open `reports/Figure2.html` in a web browser): they show what you should
get, including every plot and every check.

## What is in this folder

| Path | What it is |
|---|---|
| `SCR_figures_RStudio.Rproj` | Open this first: RStudio then uses this folder as the working folder |
| `00_setup.Rmd` | Run once per computer: packages, data checksums, quick test |
| `Figure<N>.Rmd`, `FigureS<NN>.Rmd` | One notebook per main figure (1-6) and per supplementary figure or figure group (table above), every panel step by step |
| `render_all.R` | Runs every notebook and lists which ones agree with the paper |
| `R/helpers.R` | Small non-scientific helpers (paths, saving, comparing with the paper); shown inside each notebook |
| `data/processed/` | The processed input tables (gzip-compressed copies of the files used for the paper; see `data/README.md`) |
| `expected/<Figure>/` | The numbers behind every published panel (V06), used by the checks |
| `static/<Figure>/` | The published page, for visual comparison |
| `reports/` | The notebooks already rendered as HTML (`00_setup.html` and one `.html` per figure notebook) |
| `output/` | Where **your** results go (one folder per figure; safe to delete) |
| `renv.lock` | The exact R package versions used for the paper (for `renv::restore()`) |
| `CHECKSUMS.md5` | Checksums of every data, expected and static file (checked by `00_setup.Rmd`) |

## Three levels of reproduction

| Level | What it shows | Here? |
|---|---|---|
| 1. Plot reproduction | The panel can be redrawn from the published numbers (`expected/`) | example at the end of each notebook |
| 2. Scientific reproduction from processed inputs | Every plotted number, test and P value follows from the processed tables | **yes, the main content of each notebook** |
| 3. Full reproduction from raw data | The processed tables themselves follow from raw reads, genome alignments, RNAz, AIUPred... | no: needs the authors' server and the release pipeline `SCR_insects_paper/`; each notebook names the upstream step of each input |

## Requirements and run time (Figure 2)

- R 4.5 (tested with 4.5.1 on Linux), RStudio with its built-in pandoc; the R packages listed in
  `00_setup.Rmd` plus their dependencies (exact versions in `renv.lock`; some come from Bioconductor).
- Memory: about 3.5 GB of RAM at peak, so a computer with 8 GB or more is recommended.
- Time: about 3 minutes for the whole Figure 2 notebook (the longest chunks are panel B, the 20 sequence shuffles of
  panel C and panel L).
- Disk: the folder is about 30 MB; the outputs of Figure 2 add about 5 MB.

## If a check fails

A notebook with a table that is `DIFFERENT` stops with an error in its last chunk and gives no HTML report. To get the report
anyway, run `Sys.setenv(SCR_KEEP_REPORT = "1")` first: the error becomes a warning.

- `equal (tolerance)` is fine: the numbers agree to at least 6 significant digits (this can happen with other R or
  package versions).
- `DIFFERENT` for **panel C** only, with other package versions: check that the shuffle chunk ran in one piece right
  after `set.seed(1)`, and that R is 3.6 or newer (the random-number method changed in R 3.6).
- `DIFFERENT` everywhere: run `00_setup.Rmd` again (are the data files intact? are you in the project folder?).
- Otherwise note the table name and the printed difference, and send them to the authors with the file
  `output/<Figure>/sessionInfo_<Figure>.txt`.

## Relation to the production pipeline

The notebooks are a readable, step-by-step version of the production figure scripts in the release
`SCR_insects_paper/7_figures/` (for Figure 2: `7_figures/main/fig2_panels.R`). The scientific code is the same line by
line, in figure order instead of script order. The production scripts stay the reference. The checks guarantee that
the notebook and the production pipeline give the same numbers: every table is compared with the production output.
Differences in presentation:

- the notebooks draw each panel with the authors' original per-panel ggplot code (colours, themes, sizes), while
  the production pipeline also redraws the data onto the authors' page layout with its hand-made labels (Ghostscript,
  pdftk and the Arial font are needed, so that page assembly is not in the notebooks);
- each notebook prints intermediate tables, explicit statistical tests and the statements of the paper, so that you
  can check them;
- panel I's y-axis title says "protein identity" (the production object says "nucleotide identity", which is not
  visible on the page).
