# Start here

Read [`README.md`](README.md). In short:

- **I just want the list of readthrough genes:** that is Supplementary Table T13 of the paper, 2,377 genes
  with their tier. Without running anything, the same genes with their scores are in
  `SCR_figures_RStudio/data/processed/scored_candidates_T3.tsv.gz` (one row per gene; the score is the
  column `final_score`; tier 1 = 12-15, tier 2 = 9-11, tier 3 = 6-8, tier 4 = below 6). To look up one gene (here kel, score 12, tier 1):

  ```bash
  zcat SCR_figures_RStudio/data/processed/scored_candidates_T3.tsv.gz |
    awk -F'\t' 'NR==1 || $4=="kel"' | cut -f2,4,315
  ```

  Running the pipeline writes the finished table to `results/8_tables/T13.tsv`.
- **I want to see how a figure is made:** `SCR_figures_RStudio/` (R and RStudio, data included).
- **I want to rerun the analysis:** `SCR_insects_paper/` (Linux; get the data with `download_data.sh`).
- **I am looking for the script behind a figure, a table or a number:** `SCR_insects_paper/PAPER_MAP.tsv`.
- **A word I do not know:** `SCR_insects_paper/docs/GLOSSARY.md`.

## Two things that surprise first-time readers

**File names keep the table numbers of the preprint.** In the paper, `T9` (the screen) is Table T5,
`T7` (selected hits) is T6, `T12` (luciferase readings) is T11, and `T3` (the readthrough catalogue) is T13.
File names, column names and notebook text still use the old numbers; the numbers of the paper are the ones
in `PAPER_MAP.tsv` and in `results/8_tables/`.

**One extra figure.** The pipeline writes 58 figure files: the 57 figures of the paper (Figures 1-6 and
Supplementary Figures S1-S51) plus `S52`, an additional analysis of how stable the Figure 5 clusters are to
noise. S52 is not a figure of the paper.
