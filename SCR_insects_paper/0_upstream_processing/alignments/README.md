# Alignments of 23 fly species, one per gene

**What this does.** It downloads the public whole-genome alignment and cuts out one alignment (MSA) per gene, for the CDS, for the
readthrough extension and for the whole mRNA. [`conservation/`](../conservation/README.md) and
[`rna_structures/`](../rna_structures/README.md) start from these files.

## 1. Install the programs, only once

Type this in the folder `SCR_insects_paper/0_upstream_processing/`:

```bash
conda env create -f ../config/python_step0.yml
conda activate scr_step0
```

## 2. Try the small test (about 1 minute, no download)

```bash
bash test_step0.sh
```

It takes four real genes through the three topics and compares the results with the published values. **Did it work?** The last line
says `ALL OK`.

## 3. Download the alignment from UCSC

The alignment is [multiz27way for dm6](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/). The second file, the "chain",
converts gene positions from the old fly genome (dm3, FlyBase r5.57) to the new one (dm6).

**To start small**, take only chromosome 4 (8 MB, 79 genes):

```bash
mkdir -p ucsc
wget -P ucsc https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDm6.over.chain.gz
wget -P ucsc https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/maf/chr4.maf.gz
```

**For all genes**, take the other chromosomes too (1.1 GB):

```bash
for c in chr2L chr2R chr3L chr3R chrX chrY chrUn_CP007081v1; do
  wget -P ucsc https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/maf/$c.maf.gz
done
```

Check that the files arrived complete; every line should say `OK`:

```bash
wget -O ucsc/md5sum.txt https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/maf/md5sum.txt
(cd ucsc && md5sum -c --ignore-missing md5sum.txt)
```

## 4. Cut out the genes

```bash
python3 alignments/get_alignments.py --regions alignments/regions_r5.57.tsv.gz \
  --chain ucsc/dm3ToDm6.over.chain.gz --maf ucsc/chr*.maf.gz --out my_alignments --write-maf
```

| Result | Content | Used by |
|---|---|---|
| `my_alignments/main/` | CDS with its stop codon, one FASTA file per gene | `conservation/` |
| `my_alignments/extension/` | from the stop codon to the next one, one FASTA file per gene | `conservation/` |
| `my_alignments/mrna_maf/` | whole mRNA, one MAF file per gene | `rna_structures/` |
| `my_alignments/mrna_dm6.gtf` | positions of the mRNAs in dm6 | `rna_structures/` |
| `my_alignments/report.tsv` | for each gene: `ok`, or why there is no alignment | you |

With chromosome 4 only, the genes of the other chromosomes are listed as `chromosome file not given`. That is expected.

## What was tested

- **Chromosome 4, all 79 genes:** the conservation values of the CDS and of the extension are equal to the published ones. Only
  the number of removed gap columns (`Excluded_positions`) differs, for two extensions.
- **RNA structures, 8 genes of chromosome 4:** all 24 published windows were found again, with the same scores.
- **All chromosomes:** only the conversion of the positions was tested. The other chromosomes were not cut out.

## Known differences from the published files

- Four genes (FBgn0046698, FBgn0053499, FBgn0067861, FBgn0085556) have no CDS alignment here, because their positions cannot be
  converted to dm6 as one piece. The same holds for four mRNAs.
- One gene (FBgn0085692) lies on a small piece of the genome (`chrUn_DS483646v1`) that has no file at UCSC.
- For 11 genes the CDS has another length than in the published table. The authors corrected some genes by hand.

## Files

| File | Content |
|---|---|
| `get_alignments.py` | cuts out the alignments; `--help` explains the files |
| `regions_r5.57.tsv.gz` | positions of the CDS, extension and mRNA of 12,989 genes |
| `make_regions.py` | how that table was made from the annotation |

`get_alignments.py` was written for this release. It replaces the original steps (UCSC `liftOver`, PHAST `maf_parse` and scripts of the
authors).
