# Step 7 – Figures

**Read the notebook:** `7_main_figures.Rmd` (what each figure shows, full code, the rendered pages). From
`SCR_insects_paper/`: `Rscript --vanilla -e 'rmarkdown::render("7_figures/7_main_figures.Rmd")'`

| Part | Runner | Output (in `results/7_figures/`) | Status |
|---|---|---|---|
| Main Figures 1, 2, 4 | `main/run_main_figures.sh` (~7 min, ~4 GB RAM) | `main/Figure{1,2,4}.pdf/.png`, `main/individual_panels/` | done; pages pixel-identical to the paper's figures (`../../verification/verification_main_figures_V06.tsv`); Fig. 1F on one transcript per gene (2026-12-07). Re-checked 2026-12-07 after the axis-keeping bases (`static/bases/`): Figs 1, 2, 4 = accepted renders, 0 pixels differ at 100 dpi (Fig. 1 with panel F rebuilt from the shipped `fig1F_metagene_aggregate_SELML`; an older `results/` folder made from the superseded aggregate differs in panel F) |
| Figure 5 | `figure5/run_figure5.sh` (~3 min, ~2.5 GB RAM) | `figure5/Figure5.pdf/.png`, `figure5/work/` | done; annotated page (legends, headers, genes of interest, GO terms, circled cluster numbers) added 2026-12-07: the runner reproduces the accepted render `Figure5_..._sepnorm_r4` with 0 differing pixels at 200 dpi. No interpretation inset |
| Supplementary figures S2-S8, S10, S16-S18, S32 | `supplementary/run_supplementary_figures.sh` (~2 min; S32 needs the main figures first) | `supplementary/<figure>/` (PDF, PNG, plotted numbers), `supplementary/SUMMARY.tsv` | done; 27/27 tables identical, 14/14 pages pixel-identical to the working project (`../../verification/verification_step7_supplementary_V06.tsv`). Updated 2026-12-07 to the accepted renders: S06/S07 (legend keys), S08 (r8 layout; tables identical, star labels a few pixels higher than in the accepted r8, which came from an intermediate script state), S16 (r12 layout plus `paste_reference_legend.sh` with `layout/S30_reference_legend_crop.pdf`; 0 pixels differ; needs pdftocairo and inkscape), S32 (group labels). S06/S07 and S32 not re-rendered after the port |
| Supplementary figures S9, S11-S15, S35, S36, S38, S40-S42 | `supplementary/run_supplementary_profiles.sh` (~3 min; needs Figure 5 first) | `supplementary_profiles/<figure>/` | done; numbers match (Fig. 5, S36, S38: RNA-seq and Ribo-seq normalised separately; S40: APPRIS transcript set); S35/S36 points are jittered without a seed (`../../verification/verification_step7_profiles_V06_r2.tsv`) |

Every panel is saved as its own PDF together with the numbers it plots (`*.tsv`) and the plot object (`*.rds`).

**Paper numbering and check (2026-12-10).** `collect_paper_figures.sh` copies every figure to `results/7_figures/paper/` under its paper number (S34-S39 and S45-S47 follow the two-block Figure 5; S40-S43 are the robustness figures; S48 = static image; S49 = GSE99920 check).
Compared with the working project's accepted figures (zero differing pixels at 60 dpi unless listed): identical for Figs 1, 2, 4, 5 and most supplementary figures. Known differences:
- Fig. 3 (0.07 % of pixels): the only figure that still differs from the accepted one (point placement); all other 55 PDFs are identical at 50 dpi (2026-12-10, after porting the r8 wet-lab layout, the S8/S14 script updates and the S36 runner settings).
- S38: the accepted S38 was rebuilt on 2026-12-10 from the same table as the release (DECISIONS S33); the two now agree.
- S39 (background share) is drawn from shipped values; the calculation is not in the release.

**Static figures** (`static/`, not computed): S19, S20, S21 (cropped as on the published page), S24, S39, S43, and S1 (`static/S01_scheme/`, the corrected scheme). Wrap them with `python3 -I static/make_static_pages.py <outdir>`.

**Provenance:** the scripts in `main/` and `supplementary/` are copies of the working project's `workflow/figures/` scripts. The only
change: paths into the inputs became `file.path(WP, "...")` (`WP` = the folder with the inputs, from `config/paths.sh`),
and the layout helper is sourced from `main/`. Settings used: `FIG_REVISION_FIXES=0`, as for the figures of the paper.

**Fonts (main figures).** The page-layout scripts (`main/reference_layout_helpers.R`, `fig1/fig4_reference_layout.R`,
`export_panels.R`) ask for the font "Arial" by name; the system font library (fontconfig) decides which file is used.
The paper's pages were made on a machine where Arial is installed; without it, fontconfig substitutes a look-alike
(usually Liberation Sans). The numbers are the same, but the text looks slightly different and the pages are not
pixel-identical to the paper. Check with `fc-match Arial` (should name an Arial file) and `pdffonts
results/7_figures/main/Figure1.pdf` (should list ArialMT). The supplementary-figure scripts do not ask for Arial (R's
default sans-serif font).

## Supplementary figures: what each shows and what to check

Terms are explained in `../docs/GLOSSARY.md`. Files are in `results/7_figures/supplementary/<folder>/`. The numbers
quoted are those of the paper's final analysis (they are in the files named, so a rerun can be checked against them).

| Figure (folder) | What it shows | What to check, and where |
|---|---|---|
| S17 (`S17`) | The Ribo-seq features of the training genes (conserved SCR vs ultrastop), split by how many of the three models call each gene | `S17_numbers.tsv`: most conserved SCR genes are called by all 3 models (263 of 353), most ultrastop genes by none (299 of 377) |
| S4A (`S04`) | How much each of the 32 features contributes to each final model | `S04_importance_sorted.tsv`: features ranked by mean importance; this order is reused in S19/S20 |
| S8 (`S08`) | Venn diagrams: training genes and atlas genes vs published readthrough gene sets | `S08_numbers.tsv`: every set size and overlap |
| S18 (`S18`) | The score components (e.g. stop-spanning reads) by tier | `S18_numbers.tsv`: tier sizes (295/704/946/432) and the tier comparisons with their P values; tier 4 is lower than tiers 1-3 for stop-spanning reads |
| S19, S20 (`S19_S20`) | Each of the 32 features across confidence groups, with ultrastop genes as control | `S19_S20_group_sizes.tsv`, `S19_S20_medians.tsv` |
| S21 (`S21`) | Ribo-seq support and evolutionary signatures across tiers (a gradient from tier 1 to tier 4) | `S21_numbers.tsv`: tier boundaries 12/9/6 and trend tests. Group sizes here count genes with data for each panel, so they can be smaller than the tier sizes of T3 |
| S23 (`S23`) | GO biological-process terms enriched among tier 1-2 genes | `S23_numbers.tsv`: 931 tier 1-2 genes tested against a background of 8,338 expressed genes; `S23_GO_BP_high_simplified.tsv`: the terms shown |
| S30 (`S30`) | Nucleotide context around the stop codon (15 nt before it and 15 nt after it, positions +4 to +18), by tier and stop codon | `S30_numbers.tsv`: genes per tier and stop codon |
| S31 (`S31`) | PhyloCSF of the extensions (at least 30 codons) in the three reading frames, by group | `S31_paper_min30codons_numbers.tsv`: genes per frame and group (frame 0 = the extension's own reading frame) |
| S32 (`S32`) | Readthrough extensions predicted to change the protein's localisation (DeepLoc) | `S32_numbers.tsv`: 14 of 999 tier 1-2 genes (1.4 %) vs 9 of 1,378 tier 3-4 genes; the genes are in `S32_changed_localizations.tsv` (= Suppl. Table T6) |
| S46 (`S46`) | Extension length of proteins with readthrough peptides, by type of proteomics evidence | `S46_numbers.tsv`: genes and median extension length per group |

**Note on S23:** the background is the gene list of the original expression table, which was built on a different
transcript choice than the atlas. It is gene-level, so the effect is probably small. Kept as in the paper (author
decision, 2026-12-04).
