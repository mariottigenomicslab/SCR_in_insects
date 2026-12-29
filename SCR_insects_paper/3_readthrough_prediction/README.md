# Step 3 – Readthrough prediction

**Question answered:** which *Drosophila* genes show stop codon readthrough, and how confident are we?

**In one sentence:** three machine-learning models learn the Ribo-seq "fingerprint" of known readthrough genes, call
new candidates, and each candidate gets the published 0–15 evidence score and a tier.

| Script | What it does | Output (in `results/3_readthrough_prediction/`) | Time |
|---|---|---|---|
| `0_build_model_inputs.R` | One row of 32 Ribo-seq features per gene, gene labels, fixed cross-validation splits | `model_inputs/` | < 1 min |
| `1_cross_validation.R` | Tests the models on genes they did not see (5 × 5-fold cross-validation) | `cross_validation/` | ~5–10 min |
| `2_final_model.R` | Trains the final models on all labelled genes; predicts every gene | `final_model/` | ~1 min |
| `3_score_candidates.R` | Candidates (≥ 1 model) and the 0–15 score | `candidates/` | < 1 min |
| `4_final_catalogue.R` | Expression filter for new candidates, tiers (score limits 12, 9 and 6) → **Suppl. Table T13** | `catalogue/` | seconds |
| `5_heldout_performance.R` | Accuracy, sensitivity, specificity, AUC on held-out genes, with 95 % CIs | `performance/` | ~1 min |
| `lib_prediction.R` | Shared functions (not run on its own) | – | – |

**Run everything** (from the folder `SCR_insects_paper/`):
```
bash 3_readthrough_prediction/run_step3.sh 8      # 8 = number of CPU cores to use
```
Each script refuses to overwrite earlier results. To rerun, rename the old output folder first.

**Inputs:** listed in `config/paths.R` (per-gene Ribo-seq features from step 2, annotation tables, and the tables used
by the score).

**Key terms:** *conserved SCR gene* = readthrough known from evolutionary conservation (positive examples);
*ultrastop gene* = gene with a strong double stop, used as negative example; *CDS density* = mean footprint coverage
of the coding sequence (a measure of expression); *tier* = score class (tier 1 = strongest evidence).
