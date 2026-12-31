# Step 7 – Figures

**To read the step:** open `7_main_figures.html`.

**After `run_all.sh`, the 57 figures of the paper (Figures 1-6 and Supplementary Figures S1-S51) are in
`results/7_figures/paper/`, under their paper numbers.** One further file, `S52`, is an additional robustness
analysis that is not a figure of the paper; it is produced by the same step and kept here because Figure 5
refers to it. The list of the figures, with the
file behind each one, is `../config/paper_figures.tsv`.

To make one group of figures (from `SCR_insects_paper/`):

| Figures | Script (in `7_figures/`) | Time | Run first |
|---|---|---|---|
| 1, 2, 4 | `main/run_main_figures.sh` | 7 min | steps 2-4 |
| 5 | `figure5/run_figure5.sh` | 3 min | step 3 |
| S4, S8, S17-S21, S23, S29-S32, S46 | `supplementary/run_supplementary_figures.sh` | 25 min | main figures |
| S2, S11-S13, S22, S24-S28, S48, S50, S52 | `supplementary/run_supplementary_profiles.sh` | 3 min | Figure 5 |
| 3, 6 and S35-S45, S47, S49 | step 5 | | |
| S3, S5-S7, S9, S10 | step 6 | | |
| S1, S14-S16, S33, S34, S51 | images in `static/`, not computed | | |

For Figures 1, 2 and 4, each panel is also saved alone as a PDF, with the numbers it shows (`.tsv`), in
`results/7_figures/main/individual_panels/`.

**How it was checked:** the figures were compared with those of the paper.

## Supplementary figures: what each shows and what to check

Files are in `results/7_figures/supplementary/<folder>/`. The numbers below are those of the paper, so you can compare your run with them.

| Figure (folder) | What it shows | What to check, and where |
|---|---|---|
| S17 (`S17`) | The Ribo-seq features of the training genes (conserved SCR vs ultrastop), split by how many of the three models call each gene | `S17_numbers.tsv`: most conserved SCR genes are called by all 3 models (263 of 353), most ultrastop genes by none (299 of 377) |
| S4A (`S04`) | How much each of the 32 features contributes to each final model | `S04_importance_sorted.tsv`: features ranked by mean importance; this order is reused in S19/S20 |
| S8 (`S08`) | Venn diagrams: training genes and atlas genes vs published readthrough gene sets | `S08_numbers.tsv`: every set size and overlap |
| S18 (`S18`) | The score components (e.g. stop-spanning reads) by tier | `S18_numbers.tsv`: tier sizes (295/704/946/432) and the tier comparisons with their P values; tier 4 is lower than tiers 1-3 for stop-spanning reads |
| S19, S20 (`S19_S20`) | Each of the 32 features across confidence groups, with ultrastop genes as control | `S19_S20_group_sizes.tsv`, `S19_S20_medians.tsv` |
| S21 (`S21`) | Ribo-seq support and evolutionary signatures across tiers (a gradient from tier 1 to tier 4) | `S21_numbers.tsv`: tier boundaries 12/9/6 and trend tests. Group sizes here count genes with data for each panel, so they can be smaller than the tier sizes of Suppl. Table T13 |
| S23 (`S23`) | GO biological-process terms enriched among tier 1-2 genes | `S23_numbers.tsv`: 931 tier 1-2 genes tested against a background of 8,338 expressed genes; `S23_GO_BP_high_simplified.tsv`: the terms shown |
| S30 (`S30`) | Nucleotide context around the stop codon (15 nt before it and 15 nt after it, positions +4 to +18), by tier and stop codon | `S30_numbers.tsv`: genes per tier and stop codon |
| S31 (`S31`) | PhyloCSF of the extensions (at least 30 codons) in the three reading frames, by group | `S31_paper_min30codons_numbers.tsv`: genes per frame and group (frame 0 = the extension's own reading frame) |
| S32 (`S32`) | Readthrough extensions predicted to change the protein's localisation (DeepLoc) | `S32_numbers.tsv`: 14 of 999 tier 1-2 genes (1.4 %) vs 9 of 1,378 tier 3-4 genes; the genes are in `S32_changed_localizations.tsv` (= Suppl. Table T4) |
| S46 (`S46`) | Extension length of proteins with readthrough peptides, by type of proteomics evidence | `S46_numbers.tsv`: genes and median extension length per group |

**Note on S23:** the comparison group is the gene list of the original expression table. The effect on the result is probably small.
