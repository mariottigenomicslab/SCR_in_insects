# Step 5 – Experiments

**Question:** what do our experiments show? They are the reporter screen, the luciferase assays and the RT-qPCR.

**To read the step:** open `5_experiments.html`.

**To run it** (from `SCR_insects_paper/`; about 8 min; needs step 3 and RNAfold):

    bash 5_experiments/run_experiments.sh

| Figure / table | Content | Scripts | Output (in `results/5_experiments/`) |
|---|---|---|---|
| Fig. 3 (whole page) | the page of the paper, with the tier numbers of panel I filled in | `6b_figure3_published_page.R` | `figure3/Figure3.pdf/.png`, `figure3/Figure3_marks_used.tsv` |
| Fig. 3 C, E–G | reporter screen: element locations, controls, *Dark*, replicate agreement + hits | `1_build_screen_inputs.R`, `2_screen_statistics.R`, `2b_assemble_screen_tables.R`, `3_screen_panel_data.R`, `6_figure3_panels.R` | `data/`, `stats/`, `figure3/` |
| Fig. 3 H–J | dual-luciferase: basal readthrough, validation of selected genes, fly vs human cells | `5_luciferase_statistics.R`, `6_figure3_panels.R` | `stats/panel{H,I,J}_*`, `figure3/` |
| text | CARYY motif after the stop codon: active vs inactive screen genes | `4_caryy_motif.R` | `stats/motif_caryy_gene_counts.tsv` |
| Suppl. Figs S38, S39, S42, S44, S45, S49 | luciferase supplementary figures | `7_suppl_luciferase_data.R`, `8_suppl_luciferase_figures.R` | `supplementary/luciferase/`, `supplementary_figures/` |
| Suppl. Figs S35, S36, S40, S41 | screen supplementary figures | `9_suppl_screen_data.R`, `10_suppl_screen_figures.R` | `supplementary/screen/`, `supplementary_figures/` |
| Suppl. Fig. S47 | proteomics: amino acids at the stop codon position (reads the Figure 4 peptide table) | `11_suppl_proteomics_mismatch_data.R`, `12_suppl_proteomics_mismatch_figure.R` | `supplementary/proteomics/`, `supplementary_figures/` |
| Fig. 6 A–C | effect on the first reporter: Renilla values and mRNA (RT-qPCR); panel D is a blot image | `14_boost_panelA_wells.R`, `15_boost_rtqpcr.R`, `16_figure_boosting.R` | `boosting/` |
| Suppl. Fig. S43 | reporter mRNA vs readthrough | `17_readthrough_vs_mrna.R` | `readthrough_vs_mrna/` |
| Suppl. Fig. S37 | RNA structure and motif, active vs inactive elements | `18_structure_active_inactive.R`, `19_structure_figure.R` (needs RNAfold) | `structure/` |
| Suppl. Fig. S51 | RNA folds of selected screen elements | `13_suppl_s51_sequences.R` (sequences); page = authors' drawing (`structures.ai`, copied, not redrawn) | `supplementary/rnafold/`, `supplementary_figures/S51.*` |

**Figure 3.** Panels A, B and D are drawings of the authors and are not computed.

**Input files.** Our measurements are in `1_input_data/metadata/`: screen counts (`T9_inputs.tsv.gz`), luciferase readings (`T12.tsv`) and
selected hits (`T7_curation.tsv`). File names keep the table numbers of the preprint: in the paper `T9` is Table T5, `T12` is T11 and
`T7` is T6. The RT-qPCR values of Figure 6 come with the downloaded data
(`1_input_data/source/data/inputs/rtqpcr/`).

**How it was checked:** the numbers and tables equal those of the paper
(`../../verification/verification_step5_experiments_V06_r6.tsv`, 230 comparisons).
