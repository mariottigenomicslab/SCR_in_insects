#!/usr/bin/env bash
# =============================================================================
# Upstream Ribo-seq / RNA-seq processing: FASTQ -> trimmed reads -> BAM -> P-site offsets / featureCounts tables.
#
# RECONSTRUCTED from the authors' recorded batch commands (one command per library). The options are copied exactly;
# the per-library settings (adapter, cutadapt options, strand) are in upstream_samples.tsv next to this script.
# The analysis starts from the authors' BAM files. trim and align were re-run from the raw reads for one library, with
# identical P-site counts; the other libraries were not re-run. See README.md.
#
# Usage:  bash riboseq_upstream.sh <step> <project> <sample>
#   steps: trim | revcomp (GSE99920 only) | align | psite | featurecounts
# Tools: upstream_tools.yml (cutadapt 2.8, FASTX-Toolkit, STAR 2.7.3a, Subread 2.0.1); psite needs Plastid 0.5.1.
# Directory layout: $DATA_ROOT/<project>/fastq_links/{fastq.part,fastq_trimmed,fastq_trimmed_reverse,
#   STAR_aligned_v2,BAM_files_v2,metagene,gene_counts}
# Variables you set: DATA_ROOT; STAR_INDEX (align); THREADS (default 12)
#   PSITE_ROIS (psite; default: psite_start_codon_regions.txt next to this script)
#   GTF_DIR (featurecounts; default: the folder featurecounts_annotation/ next to this script)
# =============================================================================
set -euo pipefail
STEP=${1:?step}; P=${2:?project}; S=${3:?sample}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DATA_ROOT:?set DATA_ROOT}"; THREADS=${THREADS:-12}
row=$(awk -F'\t' -v p="$P" -v s="$S" '$1==p && $2==s' "$HERE/upstream_samples.tsv")
[ -n "$row" ] || { echo "not in upstream_samples.tsv: $P $S" >&2; exit 1; }
# tabs become \x1f first: bash `read` merges consecutive tabs, so an empty column would shift all later ones
IFS=$'\x1f' read -r _ _ LIBTYPE _ ADAPTER CUTOPTS REVCOMP STRAND _ <<< "${row//$'\t'/$'\x1f'}"
D="$DATA_ROOT/$P/fastq_links"

case "$STEP" in
  trim)       # adapter found with DNApi 1.1 (recorded in the sample sheet); libraries without -a were deposited trimmed
    A=""; [[ "$ADAPTER" =~ ^[ACGT]+$ ]] && A="-a $ADAPTER"
    # raw reads: $D/<sample>.fastq.gz (fastq.part held a 50,000-read trial subset)
    mkdir -p "$D/fastq_trimmed" "$D/log_files_trim"
    (cd "$D" && cutadapt $A -j "$THREADS" $CUTOPTS "$S.fastq.gz" -o "./fastq_trimmed/$S.fastq.gz" \
        > "log_files_trim/$S.fastq.gz.trim.log") ;;
  revcomp)    # GSE99920 (Chen2017) only: library orientation corrected before alignment
    [ "$REVCOMP" = yes ] || { echo "revcomp is only for GSE99920" >&2; exit 1; }
    mkdir -p "$D/fastq_trimmed_reverse"
    zcat "$D/fastq_trimmed/$S.fastq.gz" | fastx_reverse_complement -o "$D/fastq_trimmed_reverse/$S.fastq.gz" -z ;;
  align)      # STAR defaults apply to everything not listed, e.g. --outFilterMultimapNmax 10
    : "${STAR_INDEX:?set STAR_INDEX}"
    IN="$D/fastq_trimmed/$S.fastq.gz"; [ "$REVCOMP" = yes ] && [ "$LIBTYPE" = ribo ] && IN="$D/fastq_trimmed_reverse/$S.fastq.gz"
    mkdir -p "$D/STAR_aligned_v2/$S.fastq.gz"
    STAR --genomeDir "$STAR_INDEX" --readFilesCommand zcat --quantMode GeneCounts --readFilesIn "$IN" \
      --outFileNamePrefix "$D/STAR_aligned_v2/$S.fastq.gz/" --alignSJDBoverhangMin 1 --runThreadN "$THREADS" \
      --seedSearchStartLmax 15 --outFilterScoreMinOverLread 0.66 --outFilterMatchNminOverLread 0.66 \
      --outFilterMatchNmin 0 --outFilterMismatchNmax 3 --outSAMtype BAM SortedByCoordinate ;;
      # Next: link Aligned.sortedByCoord.out.bam as BAM_files_v2[_reverse]/<sample>.bam and index it (README.md, point 5)
  psite)      # read-length-specific P-site offsets; then inspected and corrected by hand (p_offset_corrections.tsv)
    PSITE_ROIS="$(realpath "${PSITE_ROIS:-$HERE/psite_start_codon_regions.txt}")"
    mkdir -p "$D/metagene"
    (cd "$D/BAM_files_v2" && psite "$PSITE_ROIS" "../metagene/$S" --min_length 26 --max_length 40 --require_upstream \
        --count_files "./$S.bam" --aggregate) ;;
  featurecounts)  # Fig. 5 per-sample counts; -s 2 for GSE99920, -s 1 otherwise; no -M, so multi-mapping reads are NOT counted
    [ "$STRAND" != NA ] || { echo "no counting command was recorded for $P (not counted)" >&2; exit 1; }
    G="$(cd "${GTF_DIR:-$HERE/featurecounts_annotation}" && pwd)"; O="$D/gene_counts"; mkdir -p "$O"
    for gtf in main_second_orf_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf \
               114nt_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_selenoproteins.gtf; do
      (cd "$D/BAM_files_v2" && a="$G/$gtf"; [ -e "$a" ] || a="$a.gz"; featureCounts -t CDS "$S.bam" -a "$a" -g transcript_id -s "$STRAND" -o "$O/$S.${gtf%.gtf}.counts")
    done ;;
  *) echo "unknown step: $STEP" >&2; exit 1 ;;
esac
