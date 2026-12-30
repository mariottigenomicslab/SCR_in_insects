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
for t in curl STAR samtools bcftools bedtools python3; do
  command -v $t > /dev/null || { echo "STOP: $t not found. Type: conda activate stop_codon_mutations" >&2; exit 1; }
done
python3 -c "import numpy, pandas, pysam" || { echo "STOP: Python modules missing. Type: conda activate stop_codon_mutations" >&2; exit 1; }
# get <address> <file>: continues a download that breaks off; stops with a message after 5 attempts without progress
get () {
  local n=0 old=0 new
  until curl -sSfL -C - --connect-timeout 30 --speed-limit 1000 --speed-time 60 -o "$2.part" "$1"; do
    new=$(stat -c %s "$2.part" 2> /dev/null || echo 0)
    if [ "$new" -gt "$old" ]; then n=0; else n=$((n + 1)); fi
    old=$new
    [ $n -lt 5 ] || { echo "STOP: could not download $1
The server may be down. Start the script again later: finished files are kept." >&2; exit 1; }
    sleep ${RETRY_WAIT:-10}
  done
  mv "$2.part" "$2"
}
REF=$WORK/reference; BAM=$WORK/bam; OUT=$WORK/results
mkdir -p "$REF" "$BAM" "$OUT/codons" "$FASTQ_DIR"
awk -F'\t' -v t="$RUNS" 'NR > 1 && $2 ~ t' "$HERE/samples.tsv" > "$OUT/samples_used.tsv"
[ -s "$OUT/samples_used.tsv" ] || { echo "no sample name contains '$RUNS'" >&2; exit 1; }

echo "== 1. genome (Release 6) and stop codons"
cd "$REF"
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic
# chromosomes get their FlyBase names (2L, 2R ...), as in DEST
if [ ! -s genome.fa.fai ]; then
  [ -s genome.fna.gz ] || get $NCBI.fna.gz genome.fna.gz
  gzip -dc genome.fna.gz | awk 'NR == FNR {name[$1] = $2; next}
    /^>/ {id = substr($1, 2); print ">" ((id in name) ? name[id] : id); next} {print}' "$HERE/chromosome_names.tsv" - > genome.fa
  samtools faidx genome.fa
fi
if [ ! -s genes.gtf ]; then
  [ -s genomic.gtf.gz ] || get $NCBI.gtf.gz genomic.gtf.gz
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
    get "https://$url" "$reads"
    echo "$md5  $reads" | md5sum -c --quiet - || { rm -f "$reads"; echo "STOP: $run: damaged download, start again" >&2; exit 1; }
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
    # the paper used the table of 24 August 2024, which DEST replaced by this one (see README.md)
    DEST=https://berglandlab.pods.uvarc.io/vcf/dest.mel.all.PoolSNP.001.50.11Dec2026.ann.vcf.gz
    DEST_VCF=$WORK/$(basename $DEST)
    for f in .tbi ""; do [ -s "$DEST_VCF$f" ] || get "$DEST$f" "$DEST_VCF$f"; done
  fi
  bcftools view -R "$REF/stop_codon_positions.bed" -Oz -o dest.part.vcf.gz "$DEST_VCF"; mv dest.part.vcf.gz dest_stop_codons.vcf.gz
fi

echo "== 6. tables"
python3 "$HERE/make_tables.py" "$REF" "$OUT" "$HERE/sites.tsv"
