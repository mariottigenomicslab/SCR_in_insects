# Step 0 – From raw reads to aligned reads (optional)

**You do not need this step to reproduce the results.** The downloaded data already hold the ribosome counts of every library. Use this step to see how
the raw reads were processed, or to repeat it. `run_all.sh` does not run it.

## The idea in brief
A ribosome protects a short piece (about 30 nt) of the mRNA it is reading. Ribo-seq sequences these pieces, called
footprints. To find out where each ribosome was, the reads are cleaned, placed on the genome, and each footprint is
assigned to one position in the ribosome, the P-site.

## The steps

| Step | Tool | What it does | Reads (in `<project>/fastq_links/`) | Writes |
|---|---|---|---|---|
| `trim` | cutadapt 2.8 | removes the sequencing adapter and low-quality ends; drops reads shorter than 20 nt (Ribo-seq: also longer than 40 nt) | `<sample>.fastq.gz` | `fastq_trimmed/` |
| `revcomp` | FASTX-Toolkit | GSE99920 (Chen2017) only: turns Ribo-seq reads to the orientation of the mRNA | the trimmed reads | `fastq_trimmed_reverse/` |
| `align` | STAR 2.7.3a | finds where each read comes from in the genome (at most 3 mismatches; up to 10 places per read) | trimmed reads | `STAR_aligned_v2/<sample>.fastq.gz/` |
| `psite` | Plastid 0.5.1 | for each read length, estimates the distance from the start of the read to the P-site, using start codons | `BAM_files_v2/<sample>.bam` | `metagene/<sample>_p_offsets.txt` and plots |
| `featurecounts` | featureCounts 2.0.1 | counts reads per transcript (reads mapping to several places are not counted) | `BAM_files_v2/<sample>.bam` | `gene_counts/` |

**P-site offsets were checked by eye.** Plastid makes a first estimate. The authors looked at the plot around start
codons for each library, and corrected or excluded read lengths without a clear peak. These decisions are in
`p_offset_corrections.tsv`; step 2 of the pipeline applies them.

**The offsets used in the paper are in `p_offsets/`**, one small table per library: read length (28-35 nt) and distance in nt from the start of
the read to the P-site. `p_offset_corrections.tsv` then replaces some offsets and excludes some read lengths. The line `default` is not
used. There are no files for GSE99920 and for the harringtonine library (`Zhang2018/s2_wt_harr30`).

**Multi-mapping reads.** STAR keeps reads that map to up to 10 places. The pipeline (step 2) later uses only reads that
map to one place.

## Files here

| File | Content |
|---|---|
| `riboseq_upstream.sh` | the commands: `bash riboseq_upstream.sh <step> <project> <sample>` |
| `upstream_samples.tsv` | one line per library (151: 85 Ribo-seq, 63 RNA-seq, 3 TRAP): adapter, cutadapt options, strand |
| `p_offsets/` | P-site offsets per library: `<project>__<sample>_p_offsets.txt_28_35` |
| `p_offset_corrections.tsv` | P-site offsets corrected or excluded by hand |
| `psite_start_codon_regions.txt` | regions around the start codons, for `psite` |
| `featurecounts_annotation/` | the two annotation files for `featurecounts`: main ORF and readthrough extension; 114 nt after the second stop codon |
| `upstream_tools.yml` | conda environment with the tool versions |

In `upstream_samples.tsv` the `GEO_or_SRA` column is empty; the accessions of each library are in
[`data_manifest.tsv`](../../../data_manifest.tsv).
Ignore the column `used_in_features_v1`: it refers to the preprint.

## How to run it
The example is one small library, `Patraquim2020/early_polysome_T` (199 MB of raw reads; about 6 minutes with 4 cores
after the downloads). Run everything from the folder `SCR_insects_paper/`, in one terminal.

**1. Install the tools and choose a data folder.** The second environment (Plastid) is needed only for point 6.

    conda env create -f 0_upstream_processing/riboseq_reads/upstream_tools.yml
    conda env create -f config/python_plastid.yml
    conda activate scr_upstream

    export DATA_ROOT=/path/to/data STAR_INDEX=/path/to/data/genome/indexed_genome THREADS=4
    P=Patraquim2020 S=early_polysome_T
    mkdir -p "$DATA_ROOT/$P/fastq_links" "$STAR_INDEX"

**2. Download the raw reads.** The SRA run number (SRR) of every library used in the paper is in
[`data_manifest.tsv`](../../../data_manifest.tsv), column `accession`. The column `name` is `<project>/<sample>`, written as in
`upstream_samples.tsv`. (Only the six Aspden2014 libraries are not listed: the paper does not use them.)

    awk -F'\t' -v n="$P/$S" '$2 == n {print $3}' ../data_manifest.tsv      # SRR11431992;SRX8010208;GSM4435495

The European Nucleotide Archive gives the download address and the MD5 checksum of a run:

    curl "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR11431992&result=read_run&fields=fastq_ftp,fastq_md5"

Save the file as `$DATA_ROOT/<project>/fastq_links/<sample>.fastq.gz`. If the download stops, repeat the command: it
continues where it stopped. Then compare the checksum.

    curl -C - -o "$DATA_ROOT/$P/fastq_links/$S.fastq.gz" \
      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR114/092/SRR11431992/SRR11431992.fastq.gz
    md5sum "$DATA_ROOT/$P/fastq_links/$S.fastq.gz"                        # 18f1e7e397a3910c67a24e71958ca961

**Four libraries need another download command: Pamudurti2017.** SRA stores part of the reads of these single-end
libraries as "read 2". The paper used only the "read 1" reads. The ENA file contains both groups, so it gives slightly
different counts.

| Library | Run | Reads used in the paper (read 1) | All reads (ENA file) |
|---|---|---|---|
| `ribo_lowdet_1` | SRR3297802 | 105,691,638 | 120,585,645 |
| `ribo_lowdet_2` | SRR3297803 | 104,979,873 | 119,701,379 |
| `ribo_highdet_1` | SRR3297804 | 207,199,464 | 261,354,244 |
| `ribo_highdet_2` | SRR3297805 | 218,467,718 | 281,582,245 |

For these four, use `fastq-dump` from the [SRA Toolkit](https://github.com/ncbi/sra-tools) (not in the conda environments
above) with the option `--split-files`. It writes two files, `<run>_1.fastq.gz` and `<run>_2.fastq.gz`. Keep only the
file that ends in `_1`:

    P=Pamudurti2017 S=ribo_lowdet_2 RUN=SRR3297803
    mkdir -p "$DATA_ROOT/$P/fastq_links"
    fastq-dump --split-files --gzip -O "$DATA_ROOT/$P" "$RUN"
    mv "$DATA_ROOT/$P/${RUN}_1.fastq.gz" "$DATA_ROOT/$P/fastq_links/$S.fastq.gz"

All other libraries have only one group of reads: use the ENA file as shown above.

**3. Download the genome (FlyBase r5.57) and build the STAR index**, with the authors' settings. The files take 3.4 GB
unpacked.

| File | MD5 |
|---|---|
| [dmel-all-chromosome-r5.57.fasta.gz](https://s3ftp.flybase.org/releases/FB2014_03/dmel_r5.57/fasta/dmel-all-chromosome-r5.57.fasta.gz) (50 MB) | `f6e168a1fe8741be2fdce6c2d0602b41` |
| [dmel-all-r5.57.gff.gz](https://s3ftp.flybase.org/releases/FB2014_03/dmel_r5.57/gff/dmel-all-r5.57.gff.gz) (378 MB) | `c0dbe913fe62dae2deea0012403b9049` |

    F=https://s3ftp.flybase.org/releases/FB2014_03/dmel_r5.57
    (cd "$DATA_ROOT/genome" &&
      curl -O "$F/fasta/dmel-all-chromosome-r5.57.fasta.gz" -O "$F/gff/dmel-all-r5.57.gff.gz" &&
      md5sum *.gz && gunzip *.gz &&
      STAR --runMode genomeGenerate --runThreadN "$THREADS" --genomeDir "$STAR_INDEX" \
        --genomeFastaFiles dmel-all-chromosome-r5.57.fasta --genomeChrBinNbits 12 \
        --sjdbGTFfile dmel-all-r5.57.gff --sjdbGTFfeatureExon exon \
        --sjdbGTFtagExonParentTranscript ID --sjdbGTFtagExonParentGene Parent)

STAR warns that `--genomeSAindexNbases 14` is large for this genome. The test below was done with this setting.

**4. Trim and align.**

    bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh trim  "$P" "$S"
    bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh align "$P" "$S"

For GSE99920 (Chen2017) Ribo-seq libraries, run `revcomp` between the two.

**5. Link and index the alignment file.** The next steps look for `BAM_files_v2/<sample>.bam` (GSE99920:
`BAM_files_v2_reverse/<sample>.bam`).

    D="$DATA_ROOT/$P/fastq_links"
    mkdir -p "$D/BAM_files_v2"
    ln -s "../STAR_aligned_v2/$S.fastq.gz/Aligned.sortedByCoord.out.bam" "$D/BAM_files_v2/$S.bam"
    samtools index "$D/BAM_files_v2/$S.bam"

**6. Count the P-sites of this library.** First download the data: `bash ../download_data.sh`.
You do not need to run `psite`: the P-site offsets are in `p_offsets/`.

    . config/paths.sh
    PLASTID_PY=$(conda run -n scr_plastid which python)
    awk -F'\t' -v p="$P" -v s="$S" 'NR == 1 || ($1 == p && $2 == s)' "$SAMPLES" > "$DATA_ROOT/one_library.tsv"
    for genes in all ultrastop; do
      "$PLASTID_PY" -I 2_riboseq_processing/1_psite_counts_per_library.py --bam-root "$DATA_ROOT" --mode corrected \
        --samples "$DATA_ROOT/one_library.tsv" --projects "$PROJECTS" --duplicates "$DUPLICATES" \
        --offsets-dir 0_upstream_processing/riboseq_reads/p_offsets \
        --offset-corrections 0_upstream_processing/riboseq_reads/p_offset_corrections.tsv \
        --annot-dir "$ANNOT_DIR" --unique-only --gene-set "$genes" --out "$DATA_ROOT/counts/$genes"
    done

The published counts of the same library are in `1_input_data/computed_unpacked/riboseq_unique_counts/c03/`.

**All libraries.** Repeat points 2, 4 and 5 for each library, set `BAM_ROOT` to your data folder and run
`bash 2_riboseq_processing/run_step2.sh --from-bams 4`. It reads the BAM files of all 76 libraries, GSE99920 included.

**Optional steps.** `psite` and `featurecounts` find the files they need in this folder:

    conda run -n scr_plastid bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh psite "$P" "$S"
    bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh featurecounts "$P" "$S"

**GSE99920 (Chen2017) does not need `revcomp` here.** Its reads have the opposite orientation to the mRNA. `featureCounts`
can be told so with the strand option `-s 2`, which the script sets, so the authors counted the reads aligned without
`revcomp` (in `BAM_files_v2/`). For the P-site counts with Plastid (point 6), the reads must be turned with `revcomp`
before the alignment (`BAM_files_v2_reverse/`).

## What was tested

- One library (`Patraquim2020/early_polysome_T`) was rebuilt from the public raw reads with the commands above. Its counts are **identical
  to the published ones at every nucleotide**.
- For a second library (`Dunn2013/ribo_s2_150_rep1`), the alignments, P-site offsets and gene counts are identical to the authors' files.
- For `Pamudurti2017/ribo_lowdet_2`, the counts are identical to the published ones when only the "read 1" reads are used.
  These were taken from the ENA file; `fastq-dump --split-files` was tested on a small part of the reads.
- `psite`: for `Jang2021/WT1_RP_S1`, `Patraquim2020/S2_polysome` and `Eichhorn2016/0-2_h_wisp_Chx_RPF_39`, the offsets of
  all read lengths (28-35 nt) are identical to those in `p_offsets/`.
- `featurecounts`: for `Jang2021/WT1_RP_S1` and `Patraquim2020/S2_polysome`, the counts are identical to the authors' files.
  It was not repeated for GSE99920.
- For all libraries, the commands equal those recorded by the authors.
- **Not tested:** the raw reads of the other libraries, `revcomp` on real data, and the installation of the tools with conda.

## What is missing

- The adapters were found with DNApi 1.1. That run was not recorded; the adapters are in `upstream_samples.tsv`.
