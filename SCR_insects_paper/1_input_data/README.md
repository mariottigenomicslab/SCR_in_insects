# Step 1 – Input data

## Get the data

The large input files are on Zenodo (doi [10.5281/zenodo.25559985](https://doi.org/10.5281/zenodo.25559985), 0.7 GB).
You need about 4 GB of free disk space for the data and the results.

Go to the main folder of the repository (`SCR_in_insects`) and type:

```bash
bash download_data.sh                           # downloads, checks and places the files
bash download_data.sh --from /path/to/folder    # the same, with files you already have
bash download_data.sh --check                   # only checks the files
```

Do not unpack the files in `computed/` yourself: the first run does it.

Next: [run the analysis](../../README.md#route-b-rerun-the-analysis).

## What is in this folder

| Path | Content | Comes from |
|---|---|---|
| `metadata/` | our measurements (reporter screen, luciferase) and fixed tables | this repository |
| `annotation/` | gene names and transcripts (FlyBase r5.57) | this repository |
| `source/` | annotation, conservation, sequence and settings tables; our RT-qPCR measurements | Zenodo |
| `computed/` | results of long calculations, for example the ribosome counts per library | Zenodo |
| `computed_unpacked/` | the same files, unpacked by the first run (1 to 1.5 GB) | made on your computer |
| `generators/` | the scripts that made the files in `computed/` | this repository |

Every input file is described in [`data_manifest.tsv`](../../data_manifest.tsv). `MANIFEST.tsv` tells which step reads which file. The `.md5` files
hold the checksums. `make_manifest.py` and the `package_*.sh` scripts are for the authors; you do not need them.

**Not included:** the aligned reads (BAM files). You need them only to repeat the counting of the reads
([step 0](../0_upstream_processing/riboseq_reads/README.md)).

## How the data were checked

- The whole pipeline was run from the downloaded files and gave the results of the paper
  ([`REPRODUCIBILITY.md`](../docs/REPRODUCIBILITY.md)).
- Four groups of files in `computed/` were made again with the scripts in `generators/` and compared with the included ones:
  see [`generators/README.md`](generators/README.md).
