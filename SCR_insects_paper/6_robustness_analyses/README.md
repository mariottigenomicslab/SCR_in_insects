# Step 6 – Robustness analyses

**Read the notebook:** `6_robustness_analyses.Rmd` (what each analysis asks, full code, figures, key numbers). From
`SCR_insects_paper/`: `bash 6_robustness_analyses/run_robustness_analyses.sh`, then
`Rscript --vanilla -e 'rmarkdown::render("6_robustness_analyses/6_robustness_analyses.Rmd")'`.

| Figure | Question | Scripts | Output (in `results/6_robustness_analyses/`) | Status |
|---|---|---|---|---|
| S10 | dependence among the 15 score components; leave-one-out | `1_score_component_dependence.R` | `score_component_dependence/`, `figures/S10_*` | done |
| S06 | CDS vs extension coverage of the two training classes | `2_training_class_coverage.R` | `training_class_coverage/`, `figures/S06_*` | done |
| S03 | with vs without GSE99920; held-out accuracy (also Table T2, second block) | `3_with_vs_without_GSE99920_inputs.R`, `4_with_vs_without_GSE99920.R` | `with_vs_without_GSE99920/`, `figures/S03_*` | done |
| S05/S07 | Ribo-seq metagene incl. the training classes | `2b_training_class_metagene.py` + `5_robustness_figures.R` | `training_class_coverage/`, `training_class_metagene_weighted/`, `figures/S05/S07_*` | done (`../../verification/verification_step6_SXXB_V06.tsv`) |

`5_robustness_figures.R` draws all these figures in publication layout from the saved numbers (no statistics recomputed).
Runner: `run_robustness_analyses.sh` (~2 min, < 0.5 GB RAM). Needs step 3 in `results/`. The comparison run "with
GSE99920" (same pipeline, 76 libraries, uniquely mapped reads, same folds) is shipped as data
(`with_GSE99920`, in `1_input_data/computed/`).

