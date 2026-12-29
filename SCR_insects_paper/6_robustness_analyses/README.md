# Step 6 – Do the results hold?

**In short:** we change one part of the analysis at a time and look at how much the results change.

**To read the step:** open `6_robustness_analyses.html`.

**To run it** (from `SCR_insects_paper/`; about 30 min, most of it for Figure S9; needs steps 2 and 3):

    bash 6_robustness_analyses/run_robustness_analyses.sh

| Figure | Question | Script |
|---|---|---|
| S3 | What changes if the data set GSE99920 is included? (also Table T2, second part) | `3_with_vs_without_GSE99920_inputs.R`, `4_with_vs_without_GSE99920.R` |
| S5, S7 | How are ribosomes spread around the stop codon in each group of genes, and in the training genes? | `2b_training_class_metagene.py` |
| S6 | Do the two groups of training genes differ in expression? | `2_training_class_coverage.R` |
| S9 | Are readthrough genes still found with fewer reads? (also Table T3) | `s09_coverage_thinning.sh` |
| S10 | Does the score depend on one single part of it? | `1_score_component_dependence.R` |

`5_robustness_figures.R` draws S3, S5, S6, S7 and S10. The figures are in `results/6_robustness_analyses/figures/`, S9 in
`coverage_thinning/figure/`. The analysis with GSE99920 is included as data (`1_input_data/computed/with_GSE99920.tar.gz`).
