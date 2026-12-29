# Static inputs exported from the published Supplementary Tables

Source: `media-2.xlsx` of the bioRxiv v1 submission (doi 10.64898/2026.06.10.731275); checksum in `CHECKSUMS.md5`
(the workbook itself is not shipped: download it from bioRxiv; no step reads it).
Made by `export_from_published_xlsx.R`. Values are cell contents, not recomputed.

**Table numbers.** File names here keep the table numbers of the preprint (bioRxiv v1). The paper uses new numbers:

| Preprint (file names) | T3 | T4 | T5 | T6 | T7 | T8 | T9 | T10 | T11 | T12 |
|---|---|---|---|---|---|---|---|---|---|---|
| Paper | T13 | T14 | T15 | T4 | T6 | T8 | T5 | T9 | T10 | T11 |

In this file, table numbers are those of the preprint, as in the file names.

| File | Content | Kind |
|---|---|---|
| captions.tsv | table captions | manuscript text |
| T1.tsv | Ribo-seq datasets | metadata |
| T8.tsv | proteomics results per sample (spectra, precursors, proteins) | published result, unchanged |
| T10.tsv | cells collected per sorted fraction | measurement |
| T11.tsv | primers | metadata |
| T12.tsv | raw luciferase readings | measurement |
| screen_gene_symbols.tsv | symbol of each FlyBase gene ID of the screen library (made by `make_screen_gene_symbols.py` from org.Dm.eg.db 3.21.0 and FlyBase r5.57, not from the workbook) | annotation |
| T7_curation.tsv | selected screen hits with validation outcome (`Assay`, `Status`, `Cluster on heatmap`) | manual record of the authors |
| T9_inputs.tsv.gz | per insert: raw read counts (4 sorted fractions x 2 replicates, unsorted, plasmid) and library design columns | measurement + design |
| T9_published_statistics.tsv.gz | published p, FDR, log2 median fold change | published result; **used only to check** the recomputation |

**T8** is the published proteomics result, shipped unchanged as a standalone table (user decision 2026-12-07). It was
computed by a deTELpy search against a database of July 2024 that is not part of this release; it is not recomputed and
does not depend on the readthrough catalogue of this release.

T9 derived columns and statistics are recomputed in step 5; T2-T6 are rebuilt by step 8. Steps 5 and 8 read these
files, not the workbook.

## From FASTQ to the T9 counts (traced, not rerun here)

1. Reads were processed with DiMSum 1.3, stages 3-5 (`dimsum_my_screen.sh`): vsearch read merging (min overlap 10,
   min quality 10), variant = full insert sequence. Adapters: 5' `GAAGAAAACCCCGGTCCGGATATC`, 3' `GCGGCCGCAGAGGGCAGAGGAAGTCT`.
2. The merged table `dimsum_diseasePTC_variant_data_merge.RData` is loaded by `myscreening_toledano_approach.R`
   (authors), upper-cased, and matched by exact sequence to the library design. DiMSum sample names:
   TAAA = ultra-low fraction, Low, Medium, TTC = high fraction, Untreated = unsorted; suffix 01/02 = replicate.
3. `plasmid` counts come from the sequencing provider's table `U103WRZZG0-2NGS_result.csv`, matched by sequence.
4. `final_score` was merged from the 2024 machine-learning table `three_models_joint_Jungreis_with_col_names_version2.tsv`.

The FASTQ files, the DiMSum experiment design and the RData file are not part of this release, so this chain is
documented from the code and has not been rerun. Bowtie2 alignment scripts also exist among the authors' scripts; the
analysis script reads the DiMSum table, not their output.

## Screening provenance: what each T7/T9 value comes from (2026-12-07)

| Value in T9 / T7 | Source | Recomputed in this release? | Check |
|---|---|---|---|
| insert identity, design columns (`structure_id`, `nt_seq`, `aa_seq`, species, `location`, `comment`, …) | `T9_inputs.tsv.gz` (from published T9) | no: copied | same rows and order as the published T9 |
| sorted-fraction raw counts (`ultralow01` … `high02`, `Unsorted01/02`, `plasmid`) | `T9_inputs.tsv.gz` | no: measurements, copied | from DiMSum merged variant table (steps 1-3 above) |
| `norm_*` (counts per million), `reads_allbin_rep`, `logFC_*` | computed from the counts (`5_experiments/1_build_screen_inputs.R`) | **yes** | CPM and fold changes equal to the published columns |
| `p`, `FDR`, log2 median fold change per structure | NB-GLM port of the authors' script (`5_experiments/2_screen_statistics.R`, `2b_assemble_screen_tables.R`) | **yes** | p and FDR within 3.1e-5 (relative) of the published; no FDR < 0.1 call changes |
| `final_score_library_design_2024_v2` | authors' 2024 machine-learning table (version 2), merged by sequence; used to design the library | no: copied from that table | labelled historical in T9; **not** the T3 score |
| T7 selected hits (27 elements with a screening assay; 21 genes) | `T7_curation.tsv` (authors' manual record) | the hits are recomputed (FDR < 0.1 and log2 FC > 0, medium fraction, both replicates) | the script stops unless the curated rows equal the recomputed hits |
| T7 `NA` cells | written as blank cells in the TSV and the workbook | — | formatting only |

**Not rerun here:** the FASTQ files, the DiMSum experiment design and the RData file (on the authors' storage). The
counting step itself is therefore documented from code, not reproduced from FASTQ.

**Symbols and names of T3 and T6** (`T3_symbols_established.tsv`, `T3_symbol_reconciliation.tsv`):
- `symbol`: the established symbol of each FBgn (the names used in the manuscript and figures; 2,313 genes). FlyBase r5.57
  symbol for the 64 genes without one. Key: FBgn.
- 73 established symbols are r5.57 aliases; 333 are not in r5.57 (newer FlyBase names, or unverified). Kept, not verified offline.
- `gene_name`: FlyBase r5.57 full name, with one override: FBgn0003997 is `hid` (head involution defective). Its r5.57
  record has Name `W` and fullname `Wrinkled`, but the same record lists `hid` and "head involution defective" among its
  aliases, and the gene is the one used as hid in the manuscript. The `W` label conflicts with the alias list of white
  (FBgn0003996), so the r5.57 name is not used for this gene.
