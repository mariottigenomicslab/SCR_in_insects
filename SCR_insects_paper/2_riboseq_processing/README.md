# Step 2 – Ribo-seq processing

**Question:** where are the ribosomes on each gene, and how many footprints lie after the stop codon?

**In short:** each read is turned into a ribosome position (P-site). The positions are counted in three regions of each gene: the coding
sequence, the readthrough extension and a control region after it. The counts of 67 libraries are averaged and described with
32 numbers (features) per gene.

**To read the step:** open `2_riboseq_processing.html`.

**To run it** (from `SCR_insects_paper/`):

    bash 2_riboseq_processing/run_step2.sh                  # starts from the counts per library; about 16 min
    bash 2_riboseq_processing/run_step2.sh --from-bams 4    # starts from the aligned reads; several hours

The second command needs the aligned reads (BAM files) of all libraries. They are not included;
[step 0](../0_upstream_processing/riboseq_reads/README.md) shows how to make them. It also needs Plastid. Before you start, type:

    conda env create -f config/python_plastid.yml
    echo "PLASTID_PY=$(conda run -n scr_plastid which python)" >> config/local.env
    echo "BAM_ROOT=/path/to/bam/files" >> config/local.env

| Part | Script | What it does | Needs BAM files |
|---|---|---|---|
| 2.1 | `1_psite_counts_per_library.py` | counts ribosome positions in each library | yes |
| 2.2 | `2_unique_library_sizes.py` | counts the reads of each library | yes |
| 2.3 | `3_stop_codon_reads.py` | counts reads that cross the stop codon | yes |
| 2.4 | `4_aggregate_features.py` | averages the libraries, removes artefact peaks, computes the 32 features | no |
| 2.5 | `3_stop_codon_reads.py --peak-only` | looks for a peak of ribosomes at the second stop | no |

`psite_offsets.py` holds code shared by these scripts. Results are in `results/2_riboseq_processing/`; the main file is `all/features.tsv`.

**Choices we made**

- Only reads that map to one place in the genome are used.
- Four libraries that had been deposited twice are left out.
- The nine libraries of GSE99920 (RNase T1) are left out. This leaves 67 libraries from 8 datasets.

**How it was checked:** the results equal those of the paper (`../../verification/verification_step2_V06.tsv`).
