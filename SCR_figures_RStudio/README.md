# Route A: redraw a figure

Here you can make the figures of the paper *Regulatory landscape of widespread stop codon readthrough in Drosophila* again, panel by panel, in
RStudio on your own computer. All data are included. **Tested on Linux only** (R 4.5.1).

Each figure has its own notebook. It explains the biology and the data, and shows every step: loading, filtering, statistics and
drawing. At the end it **compares your numbers with those of the paper**.

## Which notebook makes which figure

`Figure1.Rmd` to `Figure6.Rmd` make the main figures (panel D of Figure 6 is a blot image). Notebooks, folders and files
use the figure numbers of the paper (`S04` and `S08` are written with two digits).

**Table numbers are the preprint's, not the paper's.** File names, column names and notebook text keep the old
numbers: `T9` (the screen) is Table T5 of the paper, `T7` (selected hits) is T6, `T12` (luciferase readings) is
T11, and `T3` (the readthrough catalogue) is T13.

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
| S52* | `FigureS52.Rmd` |

\* S52 is not a figure of the paper: it is an additional analysis of how stable the Figure 5 clusters are to noise.

Run `Figure5.Rmd` before S11, S13, S48 and S52 (they use what it computes). The other supplementary figures have no notebook here;
the pipeline `SCR_insects_paper/` lists where each one is made (`config/paper_figures.tsv`).

## How to start

Follow [route A in the main README](../README.md#route-a-redraw-a-figure): install R and RStudio, run `00_setup.Rmd` once, then open
a figure notebook and click **Knit**.

**To make all figures at once**, type this in the *Terminal* tab of RStudio (not in the Console):

```bash
Rscript render_all.R             # all notebooks, one after the other
Rscript render_all.R 3           # 3 notebooks at the same time (Linux; needs several GB of memory each)
Rscript render_all.R 1 Figure6   # only Figure 6
```

The reports go to `output/reports/`. The file `output/RENDER_SUMMARY.tsv` lists PASS or FAIL for each notebook.

**To see the result without running anything**, open a finished report in your web browser, for example `reports/Figure2.html`.

## What is in this folder

| Path | What it is |
|---|---|
| `SCR_figures_RStudio.Rproj` | Open this first: RStudio then uses this folder as the working folder |
| `00_setup.Rmd` | Run once per computer: packages, data checksums, quick test |
| `Figure<N>.Rmd`, `FigureS<NN>.Rmd` | One notebook per main figure (1-6) and per supplementary figure or figure group (table above), every panel step by step |
| `render_all.R` | Runs every notebook and lists which ones agree with the paper |
| `R/helpers.R` | Helper functions (saving files, comparing with the paper) |
| `data/processed/` | The input tables (see `data/README.md`) |
| `expected/<Figure>/` | The numbers behind every panel of the paper, used by the checks |
| `static/<Figure>/` | The published page, for visual comparison |
| `reports/` | The notebooks already rendered as HTML (`00_setup.html` and one `.html` per figure notebook) |
| `output/` | Where **your** results go (one folder per figure; safe to delete) |
| `renv.lock` | The exact R package versions used for the paper (for `renv::restore()`) |
| `CHECKSUMS.md5` | Checksums of every data, expected and static file (checked by `00_setup.Rmd`) |

## What you can check here

- **Yes:** that every plotted number, test and P value follows from the processed tables in `data/`.
- **No:** how these tables were made from the reads. For that, see [`SCR_insects_paper/`](../SCR_insects_paper/README.md).

## Requirements and run time (Figure 2)

- R 4.5 (tested with 4.5.1 on Linux), RStudio with its built-in pandoc; the R packages listed in
  `00_setup.Rmd` plus their dependencies (exact versions in `renv.lock`; some come from Bioconductor).
- Memory: about 3.5 GB of RAM at peak, so a computer with 8 GB or more is recommended.
- Time: about 3 minutes for the whole Figure 2 notebook (the longest chunks are panel C, the 20 sequence shuffles of
  panel H and panel L).
- Disk: the folder is about 170 MB; the outputs of all notebooks add more (0.4 GB in total).

## If a check fails

A notebook with a table that is `DIFFERENT` stops with an error in its last chunk and gives no HTML report. To get the report
anyway, run `Sys.setenv(SCR_KEEP_REPORT = "1")` first: the error becomes a warning.

- `equal (tolerance)` is fine: the numbers agree to at least 6 significant digits (this can happen with other R or
  package versions). The fitted P values of Figure 3 may differ a little more (relative
  difference up to 5 x 10^-5; up to 10^-3 for the form that is not used in the paper, `refit`).
- `DIFFERENT` for **panel H of Figure 2** only: run the Figure 2 notebook again from the top.
- `DIFFERENT` everywhere: run `00_setup.Rmd` again (are the data files intact? are you in the project folder?).
- Otherwise note the table name and the printed difference, and send them to the authors with the file
  `output/<Figure>/sessionInfo_<Figure>.txt`.

## How the notebooks relate to the pipeline

The notebooks use the same calculations as the scripts in `SCR_insects_paper/`, in the order of the figure panels. The scripts there are the
reference, and every table made here is compared with theirs. The notebooks draw single panels. Only the pipeline puts the panels
together into the page of the paper.
