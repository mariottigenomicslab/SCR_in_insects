# Step 0 – From raw reads to BAM files

**This step shows how the input files were made.** `run_all.sh` does not call it, and you do not need it to reproduce the
results: the data package holds the per-library counts made from the BAM files. Use it to see how the reads were
processed, or to repeat that processing yourself. It was re-run from the raw reads for one library, with identical
counts; the other libraries were not re-run (see "How the script was checked").

## The idea in brief
A ribosome protects a short piece (about 30 nt) of the mRNA it is reading. Ribo-seq sequences these pieces, called
footprints. To find out where each ribosome was, the reads are cleaned, placed on the genome, and each footprint is
assigned to one position in the ribosome, the P-site.

## The steps

STAR version: the header of the authors' BAM file records 2.7.3a (checked for one library). Their index is in the 2.7.1a
index format, which 2.7.3a also uses.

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

**The offsets used in the paper are in `p_offsets/`**, one small table per library: read length (28-35 nt) and distance in
nt from the start of the read to the P-site. To get the final values, apply `p_offset_corrections.tsv`: it replaces some
offsets and excludes some read lengths. The last line of each table (`default`) is not used, and reads of other lengths
are discarded. The folder has 71 files: the 67 libraries of the final analysis and 4 libraries that were deposited twice
and left out. It has none for GSE99920 or for the harringtonine library (`Zhang2018/s2_wt_harr30`). The same files are in
the data package, where step 2 reads them.

**Multi-mapping reads.** STAR keeps reads that map to up to 10 places. The pipeline (step 2) later uses only reads that
map to one place.

## Files here

| File | Content |
|---|---|
| `riboseq_upstream.sh` | the commands: `bash riboseq_upstream.sh <step> <project> <sample>` |
| `upstream_samples.tsv` | one line per library (151: 85 Ribo-seq, 63 RNA-seq, 3 TRAP): adapter, cutadapt options, strand |
| `p_offsets/` | P-site offsets per library: `<project>__<sample>_p_offsets.txt_28_35` |
| `p_offset_corrections.tsv` | P-site offsets corrected or excluded by hand |
| `upstream_tools.yml` | conda environment with the tool versions |

In `upstream_samples.tsv` the `GEO_or_SRA` column is empty; the accessions of each library are in
[`data_manifest.tsv`](../../data_manifest.tsv).
`used_in_features_v1` refers to the preprint version of the analysis, not the final one.

## How to run it
The example is one small library, `Patraquim2020/early_polysome_T` (199 MB of raw reads; about 6 minutes with 4 cores
after the downloads). Run everything from the folder `SCR_insects_paper/`, in one terminal.

**1. Install the tools and choose a data folder.** `conda env create -f 0_upstream_processing/upstream_tools.yml`, then
`conda activate scr_upstream`. `psite` and the counting in point 6 need Plastid (`config/python_plastid.yml`).

    export DATA_ROOT=/path/to/data STAR_INDEX=/path/to/data/genome/indexed_genome THREADS=4
    P=Patraquim2020 S=early_polysome_T
    mkdir -p "$DATA_ROOT/$P/fastq_links" "$STAR_INDEX"

**2. Download the raw reads.** The SRA run number (SRR) of every library used in the paper is in
[`data_manifest.tsv`](../../data_manifest.tsv), column `accession`. The column `name` is `<project>/<sample>`, written as in
`upstream_samples.tsv`. (Only the six Aspden2014 libraries are not listed: the paper does not use them.)

    awk -F'\t' -v n="$P/$S" '$2 == n {print $3}' ../data_manifest.tsv      # SRR11431992;SRX8010208;GSM4435495

The European Nucleotide Archive gives the download address and the MD5 checksum of a run:

    curl "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR11431992&result=read_run&fields=fastq_ftp,fastq_md5"

Save the file as `$DATA_ROOT/<project>/fastq_links/<sample>.fastq.gz`. If the download stops, repeat the command: it
continues where it stopped. Then compare the checksum.

    curl -C - -o "$DATA_ROOT/$P/fastq_links/$S.fastq.gz" \
      http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR114/092/SRR11431992/SRR11431992.fastq.gz
    md5sum "$DATA_ROOT/$P/fastq_links/$S.fastq.gz"                        # 18f1e7e397a3910c67a24e71958ca961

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

    bash 0_upstream_processing/riboseq_upstream.sh trim  "$P" "$S"
    bash 0_upstream_processing/riboseq_upstream.sh align "$P" "$S"

For GSE99920 (Chen2017) Ribo-seq libraries, run `revcomp` between the two.

**5. Link and index the alignment file.** The next steps look for `BAM_files_v2/<sample>.bam` (GSE99920:
`BAM_files_v2_reverse/<sample>.bam`).

    D="$DATA_ROOT/$P/fastq_links"
    mkdir -p "$D/BAM_files_v2"
    ln -s "../STAR_aligned_v2/$S.fastq.gz/Aligned.sortedByCoord.out.bam" "$D/BAM_files_v2/$S.bam"
    samtools index "$D/BAM_files_v2/$S.bam"

**6. Count the P-sites of this library.** This needs the data package (`1_input_data/README.md`) and a Python with Plastid.
You do not need to run `psite`: the P-site offsets are in `p_offsets/`.

    . config/paths.sh
    PLASTID_PY=/path/to/plastid_env/bin/python
    awk -F'\t' -v p="$P" -v s="$S" 'NR == 1 || ($1 == p && $2 == s)' "$SAMPLES" > "$DATA_ROOT/one_library.tsv"
    for genes in all ultrastop; do
      "$PLASTID_PY" -I 2_riboseq_processing/1_psite_counts_per_library.py --bam-root "$DATA_ROOT" --mode corrected \
        --samples "$DATA_ROOT/one_library.tsv" --projects "$PROJECTS" --duplicates "$DUPLICATES" \
        --offsets-dir 0_upstream_processing/p_offsets --offset-corrections 0_upstream_processing/p_offset_corrections.tsv \
        --annot-dir "$ANNOT_DIR" --unique-only --gene-set "$genes" --out "$DATA_ROOT/counts/$genes"
    done

The published counts of the same library are in `1_input_data/computed_unpacked/riboseq_unique_counts/c03/`.

**All libraries.** Repeat points 2, 4 and 5 for each library, set `BAM_ROOT` to your data folder and run
`bash 2_riboseq_processing/run_step2.sh --from-bams 4`. It reads the BAM files of all 76 libraries, GSE99920 included.

**Optional steps.** `psite` needs `PSITE_ROIS` (a file of regions around start codons, made with Plastid
`metagene generate`); `featurecounts` needs `GTF_DIR` (the folder with the annotation files). These files are not part of
the release (see the last section).

## How the script was checked
It was reconstructed from the authors' recorded commands, one per library.

**All libraries, commands only.** In a dry run, where the tools only print their arguments, the trimming options,
reverse-complement, alignment and P-site commands equal the recorded ones for every library.

**One library, each step on its own** (Dunn2013, `ribo_s2_150_rep1`, 28 December 2026; cutadapt 2.8, STAR 2.7.3a,
Plastid, featureCounts 2.0.1):

| Step | Input | Result |
|---|---|---|
| `trim` | a 50,000-read trial subset of the raw reads | same counts as the original log (44,033 reads kept) |
| `align` | the 41,557,600 mapped reads, recovered from the authors' BAM file | all 63,286,288 alignment records identical (read, position, CIGAR, strand, primary or not) |
| `psite` | the authors' BAM file | offsets for 28-35 nt identical to those used by the pipeline |
| `featurecounts` | the authors' BAM file | both count tables identical |

**One library, from the raw reads to the P-site counts** (Patraquim2020, `early_polysome_T`, SRR11431992, 29 December
2026). Only public files were used: the reads from ENA, the genome from FlyBase, this script and the shipped P-site
offsets.

| Quantity | Rebuilt from raw reads | Published |
|---|---|---|
| reads kept after trimming | 5,765,895 of 5,985,799 | not in the release |
| alignments | 1,100,053 | 1,100,053 |
| alignments of reads that map to one place | 813,080 | 813,080 |
| P-site reads in the 27,474 regions of all genes | 287,230 | 287,230 |
| P-site reads in the 2,247 regions of the ultrastop controls | 18,491 | 18,491 |

The counts are identical at every nucleotide of every region.

**Not tested:** the raw reads of the other libraries; `psite` and `featurecounts` on any library other than the Dunn2013
one; `revcomp` on real data; installing the tools from `upstream_tools.yml`.

## What is not recorded or not included
- The command that made the start-codon file for `psite`.
- The two annotation files used by `featurecounts` are not part of the release. For libraries other than GSE99920 the
  recorded commands name the annotation without selenoproteins, while the count tables used in the paper were made with
  the one that includes them. The script uses the latter.
- Aspden2014 libraries have no recorded counting command.
- Adapters were identified with DNApi 1.1; that run was not recorded (the adapters themselves are).
