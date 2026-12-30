# Inputs of the generator scripts

`make_computed_inputs.sh` reads these files. You do not need them to reproduce the paper.

| File | Content | Used by |
|---|---|---|
| `stop_codon_variant_calls.vcf.gz` | variants found at the stop codons in the Ribo-seq reads (bcftools 1.18), before the quality filter; one column per library | `c04_stop_variants.R` |
| `main_orf_stop_codon.bed.gz` | position of the stop codon of each gene (FlyBase r5.57) | `c04_stop_variants.R` |
| `transcripts_stop_codons.txt.gz` | stop codon of each transcript and the bases next to it | `c04_stop_variants.R` |
| `coverage_all_genes.tsv.gz`, `coverage_ultrastop.tsv.gz` | average Ribo-seq coverage per region, from the preprint; used to choose the most translated genes for the codon adaptation index | `c09_codon_usage.R` |
| `folds_feature_table.tsv.gz`, `folds_gene_labels.tsv.gz`, `folds_gene_sets.tsv.gz` | the labelled genes, their CDS coverage and whether their extension has reads | `make_reference_folds.R` |
| `config/paths.R` | where the scripts find these files | `c04`, `c09`, `c18` |

The coverage and feature tables hold only the columns that the scripts use.
