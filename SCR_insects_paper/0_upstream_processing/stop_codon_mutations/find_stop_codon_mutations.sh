#!/bin/bash
# Is the stop codon of a gene mutated in the flies? Search in 48 RNA-seq samples (GSE122190) and in wild flies (DEST).
#   bash find_stop_codon_mutations.sh
# Settings (write them before the command, for example: WORK=/big/disk THREADS=16 bash find_stop_codon_mutations.sh):
#   WORK       folder for all files                          (default: ./work)
#   THREADS    processors to use                             (default: 8)
#   RUNS       only samples whose name contains this text    (default: all 48)
#   FASTQ_DIR  folder of the reads, <run>.fastq.gz           (default: WORK/fastq; missing files are downloaded)
#   DEST_VCF   DEST file, if you already have it with .tbi   (default: downloaded, 11 GB)
# If it stops, start it again: finished downloads and alignments are kept.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(realpath -m "${WORK:-work}"); THREADS=${THREADS:-8}; RUNS=${RUNS:-.}
FASTQ_DIR=$(realpath -m "${FASTQ_DIR:-$WORK/fastq}")
REF=$WORK/reference; BAM=$WORK/bam; OUT=$WORK/results
mkdir -p "$REF" "$BAM" "$OUT/codons" "$FASTQ_DIR"
awk -F'\t' -v t="$RUNS" 'NR > 1 && $2 ~ t' "$HERE/samples.tsv" > "$OUT/samples_used.tsv"
[ -s "$OUT/samples_used.tsv" ] || { echo "no sample name contains '$RUNS'" >&2; exit 1; }

echo "== 1. genome (Release 6) and stop codons"
cd "$REF"
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic
# chromosomes get their FlyBase names (2L, 2R ...), as in DEST
if [ ! -s genome.fa.fai ]; then
  curl -sfL -o genome.fna.gz $NCBI.fna.gz
  gzip -dc genome.fna.gz | awk 'NR == FNR {name[$1] = $2; next}
    /^>/ {id = substr($1, 2); print ">" ((id in name) ? name[id] : id); next} {print}' "$HERE/chromosome_names.tsv" - > genome.fa
  samtools faidx genome.fa
fi
if [ ! -s genes.gtf ]; then
  curl -sfL -o genomic.gtf.gz $NCBI.gtf.gz
  gzip -dc genomic.gtf.gz | awk 'BEGIN {FS = OFS = "\t"} NR == FNR {name[$1] = $2; next}
    /^#/ {print; next} {if ($1 in name) $1 = name[$1]; print}' "$HERE/chromosome_names.tsv" - > genes.gtf.part
  mv genes.gtf.part genes.gtf
fi
awk 'BEGIN {FS = OFS = "\t"} $3 == "stop_codon" {
  match($9, /gene_id "[^"]+"/);       gene = substr($9, RSTART + 9,  RLENGTH - 10)
  match($9, /transcript_id "[^"]+"/); tx   = substr($9, RSTART + 15, RLENGTH - 16)
  print $1, $4 - 1, $5, gene, tx, $7}' genes.gtf | sort -k1,1 -k2,2n > stop_codons.bed
cut -f1-3 stop_codons.bed | bedtools merge > stop_codon_positions.bed
if [ ! -s star/SAindex ]; then
  mkdir -p star
  STAR --runMode genomeGenerate --runThreadN $THREADS --genomeDir star --genomeFastaFiles genome.fa --sjdbGTFfile genes.gtf \
    --sjdbOverhang 100 --genomeSAindexNbases 12 --outTmpDir "$REF/star_tmp" > star_index.log
fi

echo "== 2. reads: download and alignment"
while IFS=$'\t' read -r run name md5 url line tissue; do
  [ -s "$BAM/$run.bam.bai" ] && { echo "$run done before"; continue; }
  reads=$FASTQ_DIR/$run.fastq.gz
  if [ ! -s "$reads" ]; then
    curl -sfL -C - --retry 10 -o "$reads.part" "https://$url"
    echo "$md5  $reads.part" | md5sum -c --quiet - || { rm -f "$reads.part"; echo "$run: damaged download, start again" >&2; exit 1; }
    mv "$reads.part" "$reads"
  fi
  tmp=$BAM/tmp_$run; rm -rf "$tmp"; mkdir -p "$tmp"
  # uniquely mapped reads get mapping quality 60
  STAR --runThreadN $THREADS --genomeDir "$REF/star" --readFilesIn "$reads" --readFilesCommand "gzip -dc" \
    --outSAMtype BAM Unsorted --outStd BAM_Unsorted --outSAMattributes NH HI AS nM NM MD --outSAMmapqUnique 60 \
    --outSAMattrRGline ID:$run SM:$run --outFileNamePrefix "$tmp/" < /dev/null \
    | samtools sort -@ $THREADS -T "$tmp/sort" -o "$tmp/$run.bam" -
  mv "$tmp/$run.bam" "$BAM/$run.bam"; samtools index "$BAM/$run.bam"
  echo "$run $name: $(grep 'Uniquely mapped reads %' "$tmp/Log.final.out" | cut -f2) uniquely mapped"
  rm -rf "$tmp"
done < "$OUT/samples_used.tsv"

echo "== 3. mutations at stop codons, all samples together (uniquely mapped reads, QUAL > 20)"
cd "$OUT"
cut -f1 samples_used.tsv | sed "s#.*#$BAM/&.bam#" > bam_files.txt
rm -rf parts; mkdir parts
# the names must end in .bed: bcftools then reads the positions as BED
split -n l/$((2 * THREADS)) -d -a 3 --additional-suffix=.bed "$REF/stop_codon_positions.bed" parts/region_
export REF
ls parts/region_* | xargs -P $THREADS -I{} bash -c 'set -euo pipefail
  [ -s {} ] || exit 0
  bcftools mpileup -f "$REF/genome.fa" -a FORMAT/AD,FORMAT/DP,INFO/AD -d 10000000 -q 60 -R {} -b bam_files.txt 2> {}.log \
    | bcftools call -mv -Ob -o {}.bcf 2>> {}.log'
bcftools concat -Ou parts/*.bcf 2> /dev/null | bcftools sort -Ou 2> /dev/null | bcftools view -i 'QUAL>20' -Oz -o mutations.vcf.gz
rm -r parts

echo "== 4. codon carried by each read at the stop"
cut -f1 samples_used.tsv | xargs -P $THREADS -I{} python3 "$HERE/count_codons.py" "$REF/stop_codons.bed" "$BAM/{}.bam" {} codons/{}.tsv.gz

echo "== 5. the same stop codons in wild flies (DEST, 753 populations)"
if [ ! -s dest_stop_codons.vcf.gz ]; then
  if [ -z "${DEST_VCF:-}" ]; then
    DEST=https://berglandlab.pods.uvarc.io/vcf/dest.all.PoolSNP.001.50.24Aug2024.ann.vcf.gz
    DEST_VCF=$WORK/dest.vcf.gz
    missing () { echo "DEST could not be downloaded. Try again later, or get the file from https://dest.bio and give it with DEST_VCF=" >&2; exit 1; }
    [ -s "$DEST_VCF.tbi" ] || curl -sfL -o "$DEST_VCF.tbi" $DEST.tbi || missing
    [ -s "$DEST_VCF" ] || { curl -sfL -C - --retry 10 -o "$DEST_VCF.part" $DEST && mv "$DEST_VCF.part" "$DEST_VCF"; } || missing
  fi
  bcftools view -R "$REF/stop_codon_positions.bed" -Oz -o dest.part.vcf.gz "$DEST_VCF"; mv dest.part.vcf.gz dest_stop_codons.vcf.gz
fi

echo "== 6. tables"
python3 "$HERE/make_tables.py" "$REF" "$OUT" "$HERE/sites.tsv"
