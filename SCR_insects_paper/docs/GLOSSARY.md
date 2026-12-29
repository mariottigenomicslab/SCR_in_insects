# Glossary

Terms used in the scripts, notebooks and result files of this release, in plain language. Where a term has a fixed
threshold, the threshold is the one used for the paper. The script named in brackets is where it is defined.

## Biology

| Term | Meaning |
|---|---|
| **Stop codon readthrough (SCR)** | The ribosome reads through the stop codon (UAA, UAG or UGA) of a gene, inserts an amino acid and keeps translating in the same frame until the next stop codon. The result is a protein with a C-terminal extension. |
| **Canonical CDS / main ORF** | The annotated protein-coding sequence, from the start codon to the annotated (canonical, "first") stop codon. |
| **Readthrough extension / second ORF** | The stretch of the 3′ UTR between the canonical stop codon and the next in-frame stop codon (the "second stop"), which is translated only if readthrough happens. |
| **Second stop** | The next in-frame stop codon after the canonical one; the end of the extension. |
| **Stop codon context** | The nucleotides just before and after the stop codon. Some contexts (e.g. a C right after the stop) favour readthrough. |
| **Conserved SCR genes** | Genes in which readthrough is supported by evolutionary conservation of the extension across *Drosophila* species (Jungreis et al.). Used as positive examples to train the models. |
| **Ultrastop genes** | Genes that end with two in-frame stop codons separated by at most one sense codon. Readthrough of the first stop cannot give a real extension, so they serve as negative examples. In the models they get a "pseudo-extension" of the same kind as real genes. |
| **Ultrastop control (figures)** | In Suppl. Figs S19-S21 the ultrastop group keeps only genes with footprints in both the CDS and the extension, as in the original analysis. |
| **Stop-to-sense variant** | A genomic or RNA-editing change that turns the stop codon into a sense codon in the studied flies. The "readthrough" of such genes is not real readthrough, so they are removed. |
| **One transcript per gene** | Every analysis uses a single, fixed transcript (isoform) for each gene, so that the CDS, extension and stop codon are unambiguous. |

## Ribo-seq and RNA-seq data

| Term | Meaning |
|---|---|
| **Ribo-seq (ribosome profiling)** | Sequencing of the ~30-nt mRNA fragments protected by ribosomes ("footprints"). It shows where ribosomes sit on each mRNA. |
| **RNA-seq** | Sequencing of the mRNA itself. Used to compare ribosome load with mRNA level (Figure 5). |
| **Library / dataset** | A library is one sequenced sample. A dataset (GEO series, e.g. GSE99920) is one published study with several libraries. |
| **Nuclease** | The enzyme used to cut the unprotected mRNA (RNase I, micrococcal nuclease, RNase T1). It shapes the footprints, so some figures are split by nuclease. |
| **GSE99920** | A dataset made with RNase T1. It is excluded from the final analysis because including it lowers how well the models predict genes they have not seen. The comparison with and without it is a supplementary figure (step 6). |
| **Uniquely mapped reads** | Reads that align to exactly one place in the genome. Only these are used, so reads from similar genes (paralogs) are not counted twice. |
| **P-site / P-site offset** | The P-site is the ribosome position whose codon is being decoded. The offset is the distance from the 5′ end of a read to its P-site, set per library and read length. |
| **Library-size normalisation** | Counts are divided by the library's number of (uniquely mapped) reads, so libraries of different depth can be averaged. |
| **Metagene profile** | The average footprint density of many genes, aligned on one landmark (start codon, stop codon or second stop). It shows typical patterns that are too weak to see in single genes (Fig. 1F, S22, S24-S28). |
| **CDS density** | Mean footprint coverage of the coding sequence; a proxy for how strongly the gene is translated. New candidates need a CDS density ≥ 0.001 (`4_final_catalogue.R`). |
| **Stop-spanning reads** | Footprints that overlap the canonical stop codon (all reads, and those in the reading frame), averaged over libraries: direct traces of ribosomes reading through. |
| **Peak at the second stop** | A local accumulation of footprints at the second stop, expected when ribosomes that read through terminate there. |

## Prediction and score

| Term | Meaning |
|---|---|
| **Features** | 32 numbers per gene computed from the Ribo-seq profiles (e.g. density in CDS and extension, their ratio, how evenly the reads are spread). They are the input of the models (`0_build_model_inputs.R`). |
| **Gini (CDS Gini)** | How unevenly footprints are spread along the CDS (0 = evenly, 1 = all on one position). One of the features. |
| **Noise removal** | Positions with extreme read pile-ups (artefacts) are removed before the features are computed. |
| **GBM, LR, NNET** | The three machine-learning models: gradient boosting machine, logistic regression, neural network. Each learns to separate conserved SCR genes from ultrastop genes using the features. |
| **Cross-validation / folds** | The labelled genes are split into 5 parts (folds); each model is trained on 4 and tested on the 5th, five times over, repeated 5 times. The split is fixed and shipped, so results are identical on every run. |
| **Held-out accuracy** | The share of correctly classified genes among genes the model did not see during training (Suppl. Table T2). |
| **Final (deploy) models** | The three models trained on all labelled genes; they make the predictions for the whole genome. |
| **Candidate** | A gene called by at least one of the three models (or a hit of the reporter screen), with footprints in its extension and no stop-to-sense variant. |
| **Evidence score (0-15)** | Number of models that call the gene (0-3) plus 12 yes/no evidence components: extension length, conservation of the stop codon and of the extension, stop-spanning reads, codon usage (GC3, CAI), peak at the second stop. A component counts 1 when the gene's value is at least the 25th percentile of the conserved SCR genes called by all three models (`3_score_candidates.R`). |
| **GC3, CAI** | GC content at the third codon position and codon adaptation index (how similar codon usage is to that of highly expressed genes). |
| **Tier** | Class of the evidence score: tier 1 = 12-15, tier 2 = 9-11, tier 3 = 6-8, tier 4 = below 6. Tier 1 is the strongest evidence. |
| **Atlas / catalogue** | All candidates that pass the expression filter, with score and tier: Suppl. Table T13. |
| **Tier precision** | Estimated share of real readthrough genes in each tier (Suppl. Table T15). |
| **Non-SCR genes** | Genes not called by any model; a comparison group in the figures. |

## Other analyses

| Term | Meaning |
|---|---|
| **PhyloCSF** | Score of whether a sequence evolves like protein-coding sequence across species. High values in an extension suggest that it is translated and under selection (Suppl. Fig. S31). |
| **RNAz** | Predicts conserved RNA secondary structures from multi-species alignments (Fig. 2). |
| **DeepLoc** | Predicts the subcellular localisation of a protein from its sequence. Comparing the canonical and the extended protein shows readthrough that may change localisation (Suppl. Fig. S32, Table T4). |
| **AIUPred** | Predicts intrinsically disordered regions of proteins (Fig. 2). |
| **GO enrichment** | Tests whether genes of a group (here tiers 1-2) are over-represented among genes with a given biological-process annotation, compared with a background of expressed genes (Suppl. Fig. S23). |
| **Reporter screen / dual-luciferase assay** | Wet-lab tests of whether a sequence makes ribosomes read through a stop codon in cells (Fig. 3; step 5). |
| **Proteomics evidence** | Peptides from public mass-spectrometry data that span a stop codon or lie in an extension: protein-level proof of readthrough (Fig. 4). |
