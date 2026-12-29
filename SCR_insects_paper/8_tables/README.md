# Step 8 – Supplementary Tables T1–T15, T17 and T18

**To run it** (from `SCR_insects_paper/`; less than 1 min; needs steps 3 to 7):

    bash 8_tables/run_tables.sh

The code is explained in `8_supplementary_tables.Rmd`. All tables are made from the results; the published Excel file is not read.

Output in `results/8_tables/`: one `T<number>.tsv` per table, with the numbers of the paper, `captions.tsv` and
**`Supplementary_Tables.xlsx`** (index, one sheet per table with caption and coloured header, column definitions).

| File | What it is |
|---|---|
| `1_supplementary_tables.R` | builds all tables |
| `2_tables_to_excel.py` | Excel file; stops if a column has no definition; no value changed |
| `captions.tsv`, `columns.tsv` | captions of the paper, column definitions and header colours |

| Table | Content | Source |
|---|---|---|
| T1 | Ribo-Seq datasets | sample table, study descriptions (`1_input_data/metadata/T1.tsv`, `T1_excluded_study.tsv`) |
| T2 | classifier accuracy | step 3 |
| T3 | reduced footprint coverage | step 6 |
| T4 | localisation changes | Supplementary Figure S32 (step 7) |
| T5, T6 | screen results, selected hits | step 5, from raw counts; cluster column from Figure 5 |
| T7 | genes of the Figure 5 heatmap | Figure 5 (step 7) |
| T8–T12, T18 | proteomics datasets, cell numbers, primers, luciferase readings, termination sites | fixed tables (`1_input_data/metadata/`) |
| T13, T14, T15 | candidate genes, precision, tiers with held-out control genes | steps 3–4 |
| T16 | error rates of the peptide search (decoy and entrapment tests) | not in this release; given only in the paper |
| T17 | RT-qPCR and Renilla values | raw measurements (`1_input_data/source/data/inputs/rtqpcr/`) |

Gene symbols follow the manuscript (matched by FlyBase gene ID); gene names are FlyBase r5.57 full names.
