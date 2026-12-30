# Data availability

[`data_manifest.tsv`](data_manifest.tsv) lists the input data with accession, source, size, MD5 checksum, terms, how to get
it and the step that needs it. `UNKNOWN` means that we did not record the value. The files of the figure notebooks are
listed with checksums in `SCR_figures_RStudio/CHECKSUMS.md5` instead.

## 1. Data that come with the code

| Data | Place |
|---|---|
| tables and expected numbers for the figure notebooks | `SCR_figures_RStudio/data/`, `SCR_figures_RStudio/expected/` |
| luciferase readings, insert counts of the reporter screen, primers, dataset lists | `SCR_insects_paper/1_input_data/metadata/` |
| reporter mRNA and readthrough, 72 replicates (Suppl. Fig. S43) | `.../metadata/readthrough_vs_mRNA_per_replicate.csv` |
| gene names and transcript tables | `SCR_insects_paper/1_input_data/annotation/` |

## 2. Data on Zenodo (needed to rerun the analysis)

DOI: **10.5281/zenodo.25559985**. 13 files, 0.7 GB. `download_data.sh` gets them, checks them and puts them in place.

| File | Content | Used for |
|---|---|---|
| `author_inputs_source.tar.gz` | annotation, conservation, sequence and settings tables | most steps |
| `riboseq_unique_counts.tar.gz` | ribosome footprint counts per library | step 2 |
| `score_components.tar.gz` | codon usage, stop codon variants, screen hits | step 3 |
| `cv_folds_reference.tar.gz` | the fixed split of the training genes | step 3 |
| `with_GSE99920.tar.gz` | the same analysis with dataset GSE99920 | Suppl. Fig. S3, Table T2 |
| `riboseq_gene_profiles.tar.gz`, `riboseq_read_length_profiles.tar.gz` | footprint profiles | supplementary figures |
| `fig1F_metagene_aggregate_SELML.tar.gz` | average profile around the stop codon | Figure 1F |
| `fig1F_metagene_aggregate.tar.gz` | older version of that table | not used |
| `fig4_proteomics_cache.tar.gz` | readthrough peptides per gene | Figure 4 and related figures |
| `figure5_inputs.tar.gz`, `figure5_calls.tar.gz` | counts and readthrough calls per library | Figure 5 and related figures |
| `ARCHIVES.md5` | checksums | unpacking |

## 3. Public data that we analysed

We do not redistribute raw reads or spectra.

**Ribo-seq.** The final analysis uses 67 libraries from 8 datasets:

| Accession | Study | Libraries used |
|---|---|---|
| GSE83616 | Eichhorn et al. 2016 | 11 |
| GSE106697 | Luo et al. 2018 | 10 |
| GSE147619 | Patraquim et al. 2020 | 7 |
| GSE168878 | Jang et al. 2021 | 4 |
| GSE52799 | Kronja et al. 2014 | 6 |
| PRJNA306373 | Zhang et al. 2018 | 13 |
| GSE49197 | Dunn et al. 2013 | 12 |
| GSE79626 | Pamudurti et al. 2017 | 4 |

The run number (SRR) of every library is in `data_manifest.tsv` (rows `ribo_library`; matched RNA-seq: `rna_library`,
TRAP-seq: `trap_library`). The column `note` says how a library was used:

- `used_final`: in the final analysis.
- `excluded`: four libraries that had been deposited twice, and the nine libraries of GSE99920 (Chen and Dickman 2017),
  which we use only for a comparison.
- `threshold_only`: one harringtonine library, used only to choose an expression cut-off.

**Proteomics.** 124 ProteomeXchange datasets (rows `proteomics_dataset`; Supplementary Table T8).

**Reporter screen.** Sequencing reads: European Nucleotide Archive, study
[PRJEB132931](https://www.ebi.ac.uk/ena/browser/view/PRJEB132931) (10 samples, 19 GB).

**Stop codon mutations.** 48 RNA-seq samples (GEO GSE122190) and the genomes of wild flies of [DEST](https://dest.bio) (version of 24 August 2024). The
script in `SCR_insects_paper/0_upstream_processing/stop_codon_mutations/` downloads them, with the fly genome Release 6 (NCBI GCF_000001215.4).

**Genome.** FlyBase release 5.57. **Alignments.** UCSC multiz27way (dm6).

## 4. Data that are not available here

| Data | Consequence |
|---|---|
| Aligned reads (BAM files) | step 2 starts from the counts per library. To start from reads you must download and align them yourself; that part has not been tested outside the authors' server |
| Design table and list of insert sequences for DiMSum | the counts of the reporter screen cannot be remade from the reads; the screen analysis starts from the counts per insert, which are included |
| Full table of the peptide search | Figure 4 starts from an extract of it. The script and the proteins for building the search database are in `SCR_insects_paper/0_upstream_processing/proteomics_database/` |
| Tables of accepted peptides of the entrapment test | the script is in `SCR_insects_paper/0_upstream_processing/proteomics_database/`, but without these tables the false discovery proportions **cannot be regenerated**; the values are given only in the paper |

`score_components.tar.gz` contains another, separate list of stop codon variants, found in the Ribo-seq reads. The list
and its script are in the release; the variant calls it starts from are not.

## 5. Terms of use

Data made by the authors: CC BY 4.0. Data of others keep their own terms: see
[`THIRD_PARTY.md`](THIRD_PARTY.md) and the columns `licence_or_terms` and `terms_status` of the manifest.
