# Average ribosome profiles (Figure 1F)

**What this does.** It averages, over all genes of a group, how many ribosomes sit at each position around the start codon, the
stop codon and the second stop codon. Genes with readthrough should show ribosomes after the first stop codon, and a peak at the
second one.

**Why.** Figure 1F and Supplementary Figures S22 and S24. The averaged profiles are in the downloaded data, so you do not need to
run this step.

## How it works

Five windows are kept per transcript: before the start codon, the end of the CDS, just after the stop codon, before the second
stop codon, and after it. The values of each library are averaged per gene, then averaged over the genes of a group (tiers 1-2,
tiers 3-4, ultrastop controls, other genes), leaving out the highest and lowest 5 %.

## How to run it

**You need** the aligned reads (BAM files) of all libraries, and a Python with Plastid
([`config/python_plastid.yml`](../../config/python_plastid.yml)). Counting the reads takes about an hour. The BAM files are not
included; [`riboseq_reads/`](../riboseq_reads/README.md) shows how to make them.

Type this in the folder `SCR_insects_paper/`, after `run_all.sh`:

```bash
M=0_upstream_processing/metagene_profiles

# 1. count the ribosome positions in each library (resumes if interrupted)
python3 -I $M/metagene.py quantify --mode corrected --bam-root <folder with the BAM files> \
  --out my_profiles --workers 4 --unique-only

# 2. average them over the groups of genes
python3 -I $M/metagene.py aggregate --in my_profiles \
  --scored results/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv \
  --feature-table results/3_readthrough_prediction/model_inputs/feature_table.tsv \
  --ultrastop results/2_riboseq_processing/ultrastop/features.tsv \
  --out my_profiles_average
```

`python3 $M/metagene.py --help` shows all options. `metagene_groups.py` makes the same averages for other groups of genes
(Supplementary Figures S22 and S24).

## What was tested

The published profiles were made with 67 libraries, leaving out the data set GSE99920. Keeping only one window per transcript
gives exactly the same result as keeping the whole transcript, because the average of a part equals the part of the average.
