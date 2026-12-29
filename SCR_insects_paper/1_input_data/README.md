# Step 1 – Input data

## Get the input data from Zenodo (do this first)

The code is on GitHub; the large input data will be on Zenodo (DOI: 10.5281/zenodo.25559985). From the folder that holds
`download_data.sh` (one level above `SCR_insects_paper/`):

1. Download, check and place all files:

       bash download_data.sh

   If you already have the files in a folder, use them instead: `bash download_data.sh --from <folder>`.
2. To check the files again later: `bash download_data.sh --check`.
3. **Do not unpack the `.tar.gz` files in `computed/` yourself**; the first run unpacks and checks them.
   The list of files with checksums is `BUNDLES.md5`; every file is described in `../../data_manifest.tsv`.

4. Tell the code which Python to use (numpy, pandas, scipy; plastid and pysam only to start from BAM files). The
   `python3` found first on your PATH also needs Pillow and openpyxl (figures and the Excel tables):

       echo 'PLASTID_PY=/full/path/to/python3' > config/local.env

   **For the exact published numbers** use the versions in `config/python_plastid.yml` (Python 3.9, NumPy 1.22.3,
   SciPy 1.8.0). With newer versions the neural network differs slightly (held-out accuracy and estimated tier
   precision change by less than 0.5 percentage points); genes, scores and tiers in Suppl. Table T13 stay the same.
5. Run `bash run_all.sh 4` (4 = CPU cores).

About 3 GB of free disk space is needed, plus room for the results.

## What is where

`source/` holds the authors' input data, the published files and the small configuration tables, in the folder layout of
the original working project (`WP` in `config/paths.sh` and `config/paths.R` points to it); `source/CHECKSUMS.md5`
lists them. The 463 MB gene-count table behind the GO background of Supplementary Figure S23 is not needed: the
list of gene IDs taken from it is shipped as `annotation/S10_GO_universe_genes.tsv`. BAM files are not included
(`config/local.env`: `BAM_ROOT`, optional).

**Computed inputs (author decision 2026-12-04: ship as data, compressed, with the scripts that make them).**
- `computed/*.tar.gz` (about 600 MB; not in git, deposited on Zenodo with the release) hold the data. Six archives:
  Ribo-seq counts per library, score components, reference folds, with-GSE99920 comparison, Fig. 1F and Fig. 4 caches.
- On first use, `config/paths.sh` / `config/paths.R` run `unpack_computed_inputs.sh`. It checks the archives,
  unpacks them into `computed_unpacked/` (944 MB, not in git), and checks every one of the 1,779 files against
  `CONTENTS.md5`. This takes about 20 s, once.
- `generators/` holds the scripts that rebuild each group and compare it with the shipped copy (see its README).
- `package_computed_inputs.sh` is a maintainer tool: it packs the archives from the working project.

| File | Content |
|---|---|
| `MANIFEST.tsv` | every input the release reads from the working project: path, kind (file/folder), which steps read it, the variable or script that reads it, its origin, number of files, size and md5 checksum |
| `CONTENTS.md5`, `computed/ARCHIVES.md5` | checksums of every shipped file and archive |
| `make_manifest.py` | regenerates `MANIFEST.tsv` (read-only; ~10 s): `python3 -I 1_input_data/make_manifest.py > 1_input_data/MANIFEST.tsv` |

**How the list was made.** It was built by reading the code of steps 2-8: `config/paths.sh`, `config/paths.R` and
every `file.path(WP, ...)` / `$WP/...` in the scripts and runners. A check compared it with every path string in
the release code, and nothing was missing. Two references are output defaults, not inputs, and `config/local.env`
is the machine's own settings. It is **not** a trace of an actual run. A file opened only through a name the code
builds at run time could be missing (Likely complete, not Confirmed). A fresh-clone run from the packaged inputs
will settle this.

**Added 2026-12-07** (`package_profile_inputs.sh`; made from the BAM files in the working project, so no generator is
in `generators/`): `fig1F_metagene_aggregate_SELML`, `riboseq_gene_profiles` (Figs S5, S7, S9, S12, S22, S24-S28, S50) and
`figure5_inputs` (Figure 5, S48, S13, S11, S52) and `riboseq_read_length_profiles` (S2).

## Summary (96 inputs, 2026-12-07)

| Origin | Inputs | Size | Status |
|---|---|---|---|
| `author_input` | 40 | 729 MB | data received from the authors (annotation GTFs, offsets, sequence/conservation tables, DeepLoc, PhyloCSF): now in `source/` |
| `published` | 7 | 33 MB | files of the published paper (Excel supplement, original figure PDFs for hand-drawn elements): now in `source/` (check the journal terms before redistributing) |
| `project_config` | 13 | 0.1 MB | small tables and figure elements written during the reproduction: now in `source/` |
| `computed_shipped` | 27 | 1.9 GB (590 MB packed) | made outside the release; **shipped as data** (`computed/`), generators in `generators/` |
| `computed_elsewhere` | 4 | 72 MB | used only by the old V05 mode of step 3 (`SCR_ANALYSIS=V05`); not part of the public release (author decision 2026-12-04) |
| `release_duplicate` | 5 | 66 MB | the release now makes the same file itself: switch to the release output (no data needed) |

`release_duplicate` rows: four step-2 fallbacks in `config/paths.R` (used only if release step 2 has not been run), and
the T4 input `S18_r1/S18_changed_localizations.tsv`, which is byte-identical to the release's own
`results/7_figures/supplementary/S32/S32_changed_localizations.tsv`. Pointing `config/paths.R` at the release output
would make step 8 depend on step 7 (not done yet: `config/paths.R` is shared with other sessions).

Not listed (outside the working project): the BAM files (`BAM_ROOT`) and the Python with plastid (`PLASTID_PY`), both
set in `config/local.env` and needed only for the optional BAM passes of step 2.

## Verification of the shipped data (2026-12-04)

- **Full chain from the shipped data** (`run_all.sh 4` into a new results folder, 31 min): compared with the release
  results made from the working-project originals (`../verification/verification_shipped_data_full_run.tsv`).
  229 files are byte-identical and 71 figure pages / previews pixel-identical. The remaining differences have known
  causes: `models.rds` differs in bytes only (identical predictions: `probabilities.tsv` identical); the Excel file
  differs in its file metadata only (all 12 sheets identical); the step-2 `counts` entries are links to the input folder;
  the S6 figure is drawn with a newly seeded jitter (its data tables are identical); Figure 3 (step 5) is new.
  **Confirmed: the shipped data give the same results.**
- **Generators:** `score_components` 3/3 and `cv_folds_reference` 1/1 byte-identical
  (`../verification/verification_generators_score_components_folds.tsv`). `with_GSE99920` rebuilt by the release's
  steps 2-3 with all 76 libraries (20 min, 4 cores): folds, catalogue and model inputs identical. The held-out
  predictions are identical except for one constant label column (`strategy = A1w`) present only in the shipped file.
  `ml_matrix.tsv` (a text copy of `ml_matrix.rds`, not read by the release) is not remade
  (`../verification/verification_generator_with_GSE99920.tsv`).
