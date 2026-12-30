# Step 0 – Before the pipeline (optional)

Nine topics that `run_all.sh` does not run. **You do not need them to reproduce the results of the paper**: the downloaded data
already contain what they produce. They are here so that you can see, and repeat, how those inputs were made.

**Try it first:** `bash test_step0.sh` takes four real genes through three of the topics (alignments, conservation, RNA structures) and
compares the results with the published values. It needs about 1 minute and no download. The programs it needs are in
[`alignments/README.md`](alignments/README.md).

| Folder | Question it answers | What it starts from |
|---|---|---|
| [`riboseq_reads/`](riboseq_reads/README.md) | How were the raw Ribo-seq reads cleaned and placed on the genome? | reads from public archives |
| [`annotation/`](annotation/README.md) | How were the three regions of each gene defined, and one transcript chosen per gene? | FlyBase files, two tables in the folder, and the APPRIS table (ask the authors) |
| [`metagene_profiles/`](metagene_profiles/README.md) | How were the average ribosome profiles of Figure 1F made? | the aligned reads (BAM files) that `riboseq_reads/` makes |
| [`alignments/`](alignments/README.md) | How do I get the alignments of 23 fly species for each gene? | a download from UCSC (1.1 GB; 10 MB to start small) |
| [`conservation/`](conservation/README.md) | How conserved is each gene across 23 fly species? | the files of `alignments/` |
| [`rna_structures/`](rna_structures/README.md) | Which RNA structures near the stop codon are conserved? | the files of `alignments/` |
| [`proteomics_database/`](proteomics_database/README.md) | How was the protein database of the peptide search built (Figure 4), and how is the error rate of the search measured (entrapment)? | files in this repository |
| [`stop_codon_mutations/`](stop_codon_mutations/README.md) | Is the stop codon of a gene mutated in the flies? | public data: 48 RNA-seq samples and DEST (downloaded by the script) |
| [`screen_library/`](screen_library/README.md) | How was the reporter library designed, and how were its reads counted? | counting: the public reads and two files in the folder. Design: a record of what was done, its input files are not in this release |

Not included here: the peptide search itself and its tables of accepted peptides. See [`DATA_AVAILABILITY.md`](../../DATA_AVAILABILITY.md).
