# Step 0 – Before the pipeline (optional)

Seven topics that `run_all.sh` does not run. **You do not need them to reproduce the results of the paper**: the downloaded data
already contain what they produce. They are here so that you can see, and repeat, how those inputs were made.

| Folder | Question it answers | Can you run it? |
|---|---|---|
| [`riboseq_reads/`](riboseq_reads/README.md) | How were the raw Ribo-seq reads cleaned and placed on the genome? | yes, with the reads from public archives |
| [`annotation/`](annotation/README.md) | How were the three regions of each gene defined, and one transcript chosen per gene? | yes, except for three input tables |
| [`metagene_profiles/`](metagene_profiles/README.md) | How were the average ribosome profiles of Figure 1F made? | only with the aligned reads (BAM files) |
| [`conservation/`](conservation/README.md) | How conserved is each gene across 23 fly species? | no: the alignments are not included |
| [`rna_structures/`](rna_structures/README.md) | Which RNA structures near the stop codon are conserved? | no: the alignments are not included; a test without data is included |
| [`proteomics_database/`](proteomics_database/README.md) | How was the protein database of the peptide search built (Figure 4), and how is the error rate of the search measured (entrapment)? | yes |
| [`screen_library/`](screen_library/README.md) | How was the reporter library designed, and how were its reads counted? | no: the library inputs and the reads are not included |

Analyses made by our collaborators are not here: the peptide search itself, its tables of accepted peptides, and the search for
stop codon variants in 48 RNA-seq samples. See [`REPRODUCIBILITY.md`](../../REPRODUCIBILITY.md).
