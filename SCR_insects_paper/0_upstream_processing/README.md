# Step 0 – From raw reads to BAM files

**This step documents how the input files were made. It was not re-run for the release**, and `run_all.sh` does not
call it. You do not need it to reproduce the results: the data package holds the per-library counts made from the BAM
files. Use it to see how the reads were processed, or to repeat that processing yourself.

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

**Multi-mapping reads.** STAR keeps reads that map to up to 10 places. The pipeline (step 2) later uses only reads that
map to one place.

## Files here

| File | Content |
|---|---|
| `riboseq_upstream.sh` | the commands: `bash riboseq_upstream.sh <step> <project> <sample>` |
| `upstream_samples.tsv` | one line per library (151: 85 Ribo-seq, 63 RNA-seq, 3 TRAP): adapter, cutadapt options, strand |
| `p_offset_corrections.tsv` | P-site offsets corrected or excluded by hand |
| `upstream_tools.yml` | conda environment with the tool versions |

In `upstream_samples.tsv` the `GEO_or_SRA` column is empty; take the study accessions from Supplementary Table T1.
`used_in_features_v1` refers to the preprint version of the analysis, not the final one.

## How to run it
1. Install the tools: `conda env create -f upstream_tools.yml`. `psite` needs Plastid
   (`../config/python_plastid.yml`).
2. Download the reads of a study from GEO/SRA and save each as
   `$DATA_ROOT/<project>/fastq_links/<sample>.fastq.gz`, with `<project>` and `<sample>` as written in
   `upstream_samples.tsv`. The release has no table linking sample names to SRA run numbers.
3. Build the STAR genome index from FlyBase r5.57, with the authors' settings:

       STAR --runMode genomeGenerate --runThreadN 12 --genomeDir ./indexed_genome \
         --genomeFastaFiles dmel-all-chromosome-r5.57.fasta --genomeChrBinNbits 12 \
         --sjdbGTFfile dmel-all-r5.57.gff --sjdbGTFfeatureExon exon \
         --sjdbGTFtagExonParentTranscript ID --sjdbGTFtagExonParentGene Parent
4. Run the steps in order:

       export DATA_ROOT=/path/to/data STAR_INDEX=/path/to/star_index THREADS=8
       bash riboseq_upstream.sh trim  Dunn2013 ribo_s2_150_rep1
       bash riboseq_upstream.sh align Dunn2013 ribo_s2_150_rep1

5. Make `BAM_files_v2/<sample>.bam` a link to `Aligned.sortedByCoord.out.bam` in the STAR folder, as the authors did,
   and index it (`samtools index`).
6. `psite` needs `PSITE_ROIS` (a file of regions around start codons, made with Plastid `metagene generate`);
   `featurecounts` needs `GTF_DIR` (the folder with the annotation files).
7. To continue with the pipeline, point `BAM_ROOT` to your data folder and run
   `bash 2_riboseq_processing/run_step2.sh --from-bams 4`.

## How the script was checked
It was reconstructed from the authors' recorded commands, one per library.

**All libraries, commands only.** In a dry run, where the tools only print their arguments, the trimming options,
reverse-complement, alignment and P-site commands equal the recorded ones for every library.

**One library, run on real data** (Dunn2013, `ribo_s2_150_rep1`, 28 December 2026; cutadapt 2.8, STAR 2.7.3a,
Plastid, featureCounts 2.0.1):

| Step | Input | Result |
|---|---|---|
| `trim` | a 50,000-read trial subset of the raw reads | same counts as the original log (44,033 reads kept) |
| `align` | the 41,557,600 mapped reads, recovered from the authors' BAM file | all 63,286,288 alignment records identical (read, position, CIGAR, strand, primary or not) |
| `psite` | the authors' BAM file | offsets for 28-35 nt identical to those used by the pipeline |
| `featurecounts` | the authors' BAM file | both count tables identical |

**Not tested:** trimming the full library; the chain from raw FASTQ to BAM (unmapped reads were not available to the
alignment test); `revcomp`; any other library.

## What is not recorded or not included
- The command that made the start-codon file for `psite`.
- The two annotation files used by `featurecounts` are not part of the release. For libraries other than GSE99920 the
  recorded commands name the annotation without selenoproteins, while the count tables used in the paper were made with
  the one that includes them. The script uses the latter.
- Aspden2014 libraries have no recorded counting command.
- Adapters were identified with DNApi 1.1; that run was not recorded (the adapters themselves are).
