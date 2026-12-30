# Protein database for the proteomics search (Figure 4)

**Why a special database?** A readthrough protein continues after the stop codon, and an amino acid is placed at the stop. Normal protein
databases do not contain these proteins. Here we build one that does.

**How it is built**

1. Translate the main ORF plus the readthrough extension of each transcript.
2. Put each of the 20 amino acids at the stop codon. Each protein is then in the database 20 times.
3. Add common contaminant proteins and reversed (decoy) sequences. Decoys are used to estimate the error rate of the search.

`run_all.sh` does not need this step: Figure 4 starts from the peptides that were found.

## How to run it

Type this in the folder `SCR_insects_paper/`. It takes about 1 minute.

```bash
conda create -n scr_database -c conda-forge python biopython pandas
conda activate scr_database
cd 0_upstream_processing/proteomics_database
python3 build_scr_database.py --step1-fasta main_orf_and_extension_proteins.fasta.gz --outdir my_database
```

**Did it work?** The last line says `12047 proteins x 20 aa = 240940`. The database is in the folder `my_database/`.

**To make the complete database for a search**, you also need:

- the contaminant proteins: we used a file of 381 proteins from the
  [contaminant library of the Hao group](https://github.com/HaoGroup-ProtContLib/Protein-Contaminant-Libraries-for-DDA-and-DIA-Proteomics);
- the program [Philosopher](https://github.com/Nesvilab/philosopher), which makes the decoys.

```bash
python3 build_scr_database.py --step1-fasta main_orf_and_extension_proteins.fasta.gz \
  --contaminants contaminants.fasta --philosopher /path/to/philosopher --outdir my_search_database
```

## How many of the peptides are false? The entrapment test

The search accepts some wrong peptides. To count them, we add **twins** to the database: copies of the proteins in which only the
readthrough extension is shuffled. Twins do not exist in the fly, so every twin peptide that is accepted is an error.

**Before the search:** make the twins (about 1 minute), then build the database from the new file.

```bash
python3 entrapment_fdp.py twins --fasta main_orf_and_extension_proteins.fasta.gz \
  --out-fasta proteins_and_twins.fasta --out-ratio ratio.tsv
python3 build_scr_database.py --step1-fasta proteins_and_twins.fasta --outdir my_database_with_twins
```

**Did it work?** The last line says `r = 0.8672`. `r` is the number of twin peptides divided by the number of real peptides that a search can
find. If you have ultrastop controls (transcripts with two stop codons in a row), give their names with `--controls`; they get no twin.

**After the search:** calculate the false discovery proportion (FDP) from the accepted peptides.

```bash
python3 entrapment_fdp.py fdp --table accepted_peptides.tsv --ratio 0.8672
```

The table needs one row per peptide and a column `Mapped_transcripts` with the names of its proteins, separated by `;`. If you only have the
numbers of real and twin peptides, use for example `--counts 101 2` instead of `--table`.

FDP = N_E (1 + 1/r) / (N_T + N_E), with N_T real and N_E twin peptides
([Wen et al. 2025](https://doi.org/10.1038/s41592-025-02719-x)).

## Files

| File | Content |
|---|---|
| `build_scr_database.py` | the script; `python3 build_scr_database.py --help` shows all options |
| `entrapment_fdp.py` | makes the twins and calculates the false discovery proportion; `--help` shows all rules |
| `main_orf_and_extension_proteins.fasta.gz` | the result of point 1: 12,047 proteins, one per gene. `X` marks the stop codon |

Example of a protein name: `FBtr0070002__FBgn0031085__CG9570__stopindex_211__SCR` = transcript, gene, symbol, position of the stop codon, and
`SCR` (readthrough candidate when the database was made) or `notSCR`.

## What was tested

- **Point 1:** made again for the 9,652 transcripts whose sequences are in the downloaded data. All names and sequences are identical.
- **Point 2:** gives 240,940 sequences.
- All 11,255 proteins identified in the paper are in the protein file, with the same names.
- **Not tested:** the decoy step on the full database. The database file used for the search in the paper was not available for a comparison.
- **Entrapment script:** makes the twins from the protein file and gives `r = 0.8672`. The value of `r` in the paper is different, because that
  search used another set of proteins, with ultrastop controls.

The search itself (deTELpy with MSFragger) and its tables of accepted peptides are not part of this release. The false discovery proportions of
the paper can therefore not be calculated again from this release alone.
