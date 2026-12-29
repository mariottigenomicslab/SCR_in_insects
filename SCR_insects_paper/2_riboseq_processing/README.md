# Step 2 – Ribo-seq processing

**Question answered:** where are the ribosomes on each transcript, and how many footprints lie after the stop codon?

**In one sentence:** reads are turned into ribosome positions (P-sites), counted per nucleotide in the coding sequence,
the readthrough extension and a control region, averaged over 67 libraries, and summarised into 32 features per gene.

**Read the notebook:** `2_riboseq_processing.Rmd` (explanation, full code, key results). Render it from
`SCR_insects_paper/`:
```
Rscript --vanilla -e 'rmarkdown::render("2_riboseq_processing/2_riboseq_processing.Rmd")'
```

| Part | Script | Reads BAMs? | Time | Output (in `results/2_riboseq_processing/`) |
|---|---|---|---|---|
| 2.1 | `1_psite_counts_per_library.py` | yes | ~70 min (all genes, 3 workers) + ~4 min (ultrastop) | `bam_pass/c03/{all,ultrastop}/counts/` |
| 2.2 | `2_unique_library_sizes.py` | yes | ~10 min | `bam_pass/unique_library_sizes.tsv` |
| 2.3 | `3_stop_codon_reads.py` | yes | ~9 min | `bam_pass/c08/` |
| 2.4 | `4_aggregate_features.py` | no | ~12 min | `all/features.tsv`, `ultrastop/features.tsv` |
| 2.5 | `3_stop_codon_reads.py --peak-only` | no | ~3 min | `c08/` |
| – | `psite_offsets.py` | – | – | shared P-site code (not run on its own) |

Times are from the working-project runs (2026-12-02/04, shared 16-core server).

**Run without the notebook:** `bash 2_riboseq_processing/run_step2.sh` (parts 2.4–2.5 from the provided per-library
counts) or `bash 2_riboseq_processing/run_step2.sh --from-bams 4` (everything; needs `BAM_ROOT`).

**Needs** Python 3 with plastid, pysam, numpy, pandas, scipy (`PLASTID_PY` in `config/paths.sh`).

**Final-analysis choices:** uniquely mapped reads only (NH = 1), with library sizes from uniquely mapped reads; 4
duplicated libraries removed; GSE99920 (RNase T1, 9 libraries) left out → 67 libraries in 8 datasets.

**Provenance:** the five Python files are byte-identical copies of the working project's `c03a_quantify_regions.py`,
`c03_unique_library_sizes.py`, `c08_stop_metrics.py`, `c03b_noise_features.py` and `psite_offsets.py` (md5 in
`../../verification/verification_step2_V06.tsv`). Their docstrings still mention the working-project paths; the
runner passes every path explicitly from `config/paths.sh`.
