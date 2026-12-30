# The three regions of each gene

**What this does.** For every transcript of *Drosophila melanogaster* (FlyBase r5.57) it marks three stretches of the mRNA:

1. the **canonical CDS**: the normal coding sequence, without the first 18 and last 15 nucleotides;
2. the **readthrough extension**: from the stop codon to the next stop codon in the same frame, without the first 6 nucleotides;
3. a **control region** just after the second stop codon.

It also chooses one transcript per gene, and makes the same three regions for the "ultrastop" control genes.

**Why.** Everything else counts ribosomes in these three regions. The result of this step is the set of annotation files
(`.gtf`) that the downloaded data contain, so you do not need to run it.

## The choice of one transcript per gene

Transcripts are compared in this order, until one wins: both UTRs present, no stop codon inside the CDS, the most
downstream stop codon, APPRIS principal isoform, highest average Ribo-seq coverage, longest mRNA, longest UTRs.

## How to run it

**You need** Python 3 (standard library only), R 4.5 with dplyr, tidyr and DGEobj.utils, and about 1 GB of memory. It takes about 2 minutes.

**1. Download the annotation** (FlyBase r5.57):

```bash
curl -O https://s3ftp.flybase.org/releases/FB2014_03/dmel_r5.57/gff/dmel-all-r5.57.gff.gz
curl -O https://s3ftp.flybase.org/releases/FB2014_03/dmel_r5.57/fasta/dmel-all-three_prime_UTR-r5.57.fasta.gz
```

**2. Build the regions of all transcripts.**

```bash
python3 -I build_annotation.py --gff dmel-all-r5.57.gff.gz \
  --utr-fasta dmel-all-three_prime_UTR-r5.57.fasta.gz \
  --ref-dir ../../1_input_data/source/data/inputs/curated_repo/genome_annotation_files \
  --out my_annotation
```

`--ref-dir` is only used to compare the result with the published files.

**3. Choose one transcript per gene.** First put the APPRIS table in the folder `inputs/` (see "What you also need").

```bash
Rscript --vanilla select_one_transcript.R inputs my_annotation/derived \
  ../../1_input_data/source/data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv \
  ../../1_input_data/source/data/inputs/genes_with_stop_codon_in_CDS_Jungreis2016.tsv \
  my_annotation/one_transcript_per_gene.tsv
```

**4. Build the final files** with that list:

```bash
python3 -I build_annotation.py --gff dmel-all-r5.57.gff.gz \
  --utr-fasta dmel-all-three_prime_UTR-r5.57.fasta.gz \
  --ref-dir ../../1_input_data/source/data/inputs/curated_repo/genome_annotation_files \
  --out my_annotation --selection my_annotation/one_transcript_per_gene.tsv --seleno-dir selenoproteins
```

**Did it work?** `my_annotation/final_vs_reference.tsv` compares each file with the published one. In every line, the number
of entries of the rebuild and of the reference should be equal, and the two "only in" columns should be 0.

## What you also need

Step 3 reads three tables from the folder `inputs/`. Two are there. The third comes from another project and is **not**
included: ask the authors for it.

| File | What it is | Included? |
|---|---|---|
| `all_gene_counts_CDS_feature_counts_all_transcripts.tsv.gz` | reads per transcript in each library, used to pick the transcript with the best coverage | yes |
| `main_orf_CDS_5.57_corrected_changed_gene_id_with_merged.gtf.gz` | CDS annotation with corrected gene IDs | yes |
| `appris_transcripts_data_Dmel.txt` | APPRIS principal isoforms ([appris.bioinfo.cnio.es](https://appris.bioinfo.cnio.es)) | no |

## Files

| File | Content |
|---|---|
| `build_annotation.py` | makes the three regions; `--help` shows all options |
| `select_one_transcript.R` | chooses one transcript per gene |
| `inputs/` | two tables for the choice of transcripts |
| `selenoproteins/` | three selenoprotein genes, whose lines were corrected by hand |

## What was tested

All seven published annotation files were made again and compared position by position: every transcript is identical, in both
directions. The list of chosen transcripts is identical to the original file.
