# Is the stop codon mutated in the flies?

**Why this check?** If the stop codon of a gene is mutated into an amino acid codon in the flies that were studied, its longer protein is
made without readthrough. So we looked for such mutations in flies of the same strain and laboratory as the proteomics samples.

**What is used**

- **48 RNA-seq samples** of *wDah* flies (GEO [GSE122190](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122190)): 4 genotypes,
  4 tissues, 3 replicates.
- **DEST**: the genomes of wild flies from 753 population samples ([DEST](https://dest.bio)). It shows whether a mutation also exists in nature.
  If you use it, cite the [DEST 2.0 paper](https://doi.org/10.1093/molbev/msaf132).

`run_all.sh` does not need this step.

## How to run it

You need Linux, about 40 GB of memory and 350 GB of disk. Expect one or two days: most of the time is download and alignment.
Type this in the folder `SCR_insects_paper/`:

```bash
cd 0_upstream_processing/stop_codon_mutations
conda env create -f tools.yml
conda activate stop_codon_mutations
WORK=/path/to/a/big/disk THREADS=16 bash find_stop_codon_mutations.sh
```

All data are downloaded for you. If it stops, the last lines say why. Type the last command again: finished downloads and
alignments are kept.

**To start small**, use only the samples with a given text in their name (see `samples.tsv`). DEST (11 GB) is still downloaded:

```bash
WORK=/path/to/a/big/disk RUNS=Brain_wDah_1 bash find_stop_codon_mutations.sh
```

Use a new `WORK` folder when you change `RUNS`.

**Which version of DEST?** The paper used the table of 24 August 2024. DEST replaced it on 11 December 2026, and the script downloads the
new one (`dest.mel.all.PoolSNP.001.50.11Dec2026.ann.vcf.gz`). According to the [DEST release notes](https://dest-bio.github.io/changelog),
only the names of 5 samples changed. The script does not use these names, so the results should be the same. We have not tested
the new file.

**If you already have a DEST file**, write `DEST_VCF=/path/to/the/file.vcf.gz` before the command. Its index
(`file.vcf.gz.tbi`) must be in the same folder.

## What it does

1. Gets the fly genome (Release 6) and lists all annotated stop codons.
2. Downloads the reads and aligns them to the genome (STAR).
3. Looks for mutations at the stop codons in all samples together (bcftools), with reads that map to one place only. Keeps those with QUAL > 20.
4. Counts, for every stop codon, which codon each read carries.
5. Takes the same positions from DEST.
6. Makes the two tables.

## Results

They are in `WORK/results/`:

| File | What it shows |
|---|---|
| `stop_codon_mutations.tsv` | every mutation at a stop codon, in all genes: the old and new codon, the number of reads, the frequency in DEST |
| `sites_codons.tsv` | the 84 transcripts with a readthrough peptide (`sites.tsv`): how many reads carry the stop codon, and how many another codon |

**Did it work?** With all 48 samples, the last lines should say:

- `stop codons: 30793 transcripts, 13978 genes`
- `mutations at stop codons: 224 in 208 genes`
- `stop codon becomes an amino acid: 75 in 66 genes, 29 of them also in DEST`
- `in the genes of sites.tsv: 0`
- `UGA codons with arginine in proteomics: 13; 18 of 87139 reads carry CGA`

Other versions of the programs can change these numbers a little.

**How to read it:** none of the genes with a readthrough peptide has a mutated stop codon. 18 reads of 87,139 (0.02 %) is the level of
sequencing errors.

**Mutation or RNA editing?** RNA-seq alone cannot tell them apart. The column `A_to_G_like_RNA_editing` marks changes that editing can also
make. If the change is also in DEST, which is DNA, it is a real mutation.
