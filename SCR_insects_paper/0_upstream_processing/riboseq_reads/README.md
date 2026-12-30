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

**1. Install the tools and choose a data folder.** The second environment (Plastid) is needed only for point 6 and `psite`.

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

Pamudurti2017 needs another download command: see "Two data sets that need extra care".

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

**5. Link and index the alignment file.** The next steps look for `BAM_files_v2/<sample>.bam`.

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

**Optional steps.** The paper's results do not need them again: the P-site offsets are in `p_offsets/`, and the gene counts are in
the downloaded data. The files these steps read are in this folder.

    conda run -n scr_plastid bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh psite "$P" "$S"
    bash 0_upstream_processing/riboseq_reads/riboseq_upstream.sh featurecounts "$P" "$S"

## Two data sets that need extra care

**Pamudurti2017: use only part of the reads.** SRA labels some reads of these four single-end libraries as "read 2". The paper
used only "read 1". The ENA file holds both, so it gives slightly different counts.

| Library | Run | Reads used, of all reads |
|---|---|---|
| `ribo_lowdet_1` | SRR3297802 | 105,691,638 of 120,585,645 |
| `ribo_lowdet_2` | SRR3297803 | 104,979,873 of 119,701,379 |
| `ribo_highdet_1` | SRR3297804 | 207,199,464 of 261,354,244 |
| `ribo_highdet_2` | SRR3297805 | 218,467,718 of 281,582,245 |

In point 2, download them with `fastq-dump --split-files` ([SRA Toolkit](https://github.com/ncbi/sra-tools), installed
separately). It writes one file per label. Use only the file that ends in `_1`:

    P=Pamudurti2017 S=ribo_lowdet_2 RUN=SRR3297803
    mkdir -p "$DATA_ROOT/$P/fastq_links"
    fastq-dump --split-files --gzip -O "$DATA_ROOT/$P" "$RUN"
    mv "$DATA_ROOT/$P/${RUN}_1.fastq.gz" "$DATA_ROOT/$P/fastq_links/$S.fastq.gz"

**GSE99920 (Chen2017): the reads have the opposite orientation to the mRNA.** What to do depends on the counting tool:

| To count with | Turn the reads? | Alignment file |
|---|---|---|
| Plastid (point 6) | yes: run `revcomp` between `trim` and `align` | link it in `BAM_files_v2_reverse/` instead of `BAM_files_v2/` |
| `featurecounts` | no: the script sets the strand option `-s 2` | link it in `BAM_files_v2/` |

For this data set, the step `align` always takes the turned reads. To use `featurecounts`, run its STAR command by hand on the
reads in `fastq_trimmed/`.

## What was tested

Each test compares a new result with the authors' published files. All were **identical**.

| Step | Tested on |
|---|---|
| Raw reads to P-site counts, every nucleotide | one library of each of the nine data sets (for Pamudurti2017, only the "read 1" reads); this includes `revcomp` for GSE99920 |
| `psite`: offsets for 28-35 nt | one library each of Dunn2013, Eichhorn2016, Jang2021 and Patraquim2020 |
| `featurecounts` | one library each of Dunn2013, Jang2021 and Patraquim2020 |

**Not tested:** the other libraries, `featurecounts` for GSE99920, a complete download with `fastq-dump`, and the installation of
the tools with conda.

**Not recorded:** the search for the adapters (DNApi 1.1). The adapters it found are in `upstream_samples.tsv`.
