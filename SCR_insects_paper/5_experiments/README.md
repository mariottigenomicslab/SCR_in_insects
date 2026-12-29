# Step 5 – Wet-lab experiments (reporter screen, dual-luciferase assays)

**Read the notebook:** `5_experiments.Rmd` (what each experiment measures, full code, Figure 3 D–K, key numbers). From
`SCR_insects_paper/`: `bash 5_experiments/run_experiments.sh`, then
`Rscript --vanilla -e 'rmarkdown::render("5_experiments/5_experiments.Rmd")'`.

| Figure / table | Content | Scripts | Output (in `results/5_experiments/`) | Status |
|---|---|---|---|---|
| Fig. 3 (as published) | the authors' page A–K with this catalogue's tier digits in panel I (the paper's figure) | `6b_figure3_published_page.R` (needs gs + pdftk) | `figure3/Figure3.pdf/.png`, `figure3/Figure3_marks_used.tsv` | done |
| Fig. 3 D–G | reporter screen: element locations, controls, *Dark*, replicate agreement + hits | `1_build_screen_inputs.R`, `2_screen_statistics.R`, `2b_assemble_screen_tables.R`, `3_screen_panel_data.R`, `6_figure3_panels.R` | `data/`, `stats/`, `figure3/` | done |
| Fig. 3 H–K | dual-luciferase: basal readthrough, validation of selected genes, fly vs human cells, upstream luciferase | `5_luciferase_statistics.R`, `6_figure3_panels.R` | `stats/panel{H,I,J,K}_*`, `figure3/` | done |
| text | CARYY motif after the stop codon: active vs inactive screen genes | `4_caryy_motif.R` | `stats/motif_caryy_gene_counts.tsv` | done |
| Suppl. Figs S38, S51, S42, S44, S45, S49 | luciferase supplementary figures | `7_suppl_luciferase_data.R`, `8_suppl_luciferase_figures.R` | `supplementary/luciferase/`, `supplementary_figures/` | done |
| Suppl. Figs S35, S36, S40, S41 | screen supplementary figures | `9_suppl_screen_data.R`, `10_suppl_screen_figures.R` | `supplementary/screen/`, `supplementary_figures/` | done |
| Suppl. Fig. S47 | proteomics: amino acids at the stop codon position (reads the Figure 4 peptide table) | `11_suppl_proteomics_mismatch_data.R`, `12_suppl_proteomics_mismatch_figure.R` | `supplementary/proteomics/`, `supplementary_figures/` | done |
| Suppl. Fig. S51 | RNA folds of selected screen elements | `13_suppl_s51_sequences.R` (sequences); page = authors' drawing (`structures.ai`, copied, not redrawn) | `supplementary/rnafold/`, `supplementary_figures/S51.*` | done |

Panels A–C of Figure 3 are drawings and are not generated. Runner: `run_experiments.sh` (~3.5 min, < 1 GB RAM).
Inputs: the static files in `1_input_data/metadata/` (raw screen counts, T7 record, luciferase readings), the collaborator's as-run screen output (check
only), a gene-symbol table, the luciferase construct list, the S40/S41 confidence icons, a codon table, the Figure 4
peptide table (S47), the authors' Figure 3 page and S51 drawing, and the step-3 catalogue (tier numbers under panel I only).

**Fonts.** The published-page Figure 3 redraws the tier digits and the footnote in "Arial". R takes whatever font the
system offers under that name: check with `fc-match Arial` (and `pdffonts results/5_experiments/figure3/Figure3.pdf`).
Without an Arial font installed, a similar font (e.g. Liberation Sans) is used: the values are the same, but the page
differs slightly from the authors' page in those few characters.

**Verification:** `../../verification/verification_step5_experiments_V06_r6.tsv` (230 checks). Data and statistics tables are
byte-identical to the working project's; Figure 3 panels and page are identical to the working project's on both
the earlier (V05) and the final (V06) catalogue; the release run's caption of panel I uses the short label "V06". Supplementary numbers are byte-identical and pages identical
to the working renders (r5 luciferase, r4 others); two full fresh runs are identical (labels/jitter use fixed seeds).

**Provenance:** copies of `workflow/fig3_screen_luciferase/{00,11,12,13,20,30,31}_*.R` and `workflow/figures/suppl_wetlab/l10-l80` of the working project; the only
change is that input and output paths are arguments (behaviour-preserving refactor; noted in each script's header).
Not released: `10_screen_nbglm_refit.R` (experimental re-fit from the Methods text alone). Background and
validation against the published numbers: `docs/analyses/C18_C19_screen_luciferase.md` of the working project.
