#!/usr/bin/env bash
# =============================================================================
# Count the reads of the reporter screen with DiMSum 1.3 (quality check, removing the adapters, merging the read pairs,
# finding each insert, counting). The authors' settings, with the folders as variables.
# Approach: Toledano et al. 2024, https://doi.org/10.1038/s41588-024-01878-5
#
#   FASTQ_DIR=<folder with the unpacked reads> bash run_dimsum.sh
#
# design_table.tsv tells which files belong to which sample; insert_sequences.tsv.gz lists the inserts (each one written
# twice, as DiMSum needs it). Other files can be given with DESIGN= and BARCODES=.
#
# NUM_CORES=<n>: number of cores (default 3). DiMSum needs about 5-6 GB of memory per core: 3 cores = 16 GB, 12 cores = 70 GB.
#
# The result is the table of counts per insert and sample, which step 5 of the pipeline reads
# (1_input_data/metadata/T9_inputs.tsv.gz). DiMSum: https://github.com/lehner-lab/DiMSum
# =============================================================================
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
command -v DiMSum > /dev/null || { echo "STOP: DiMSum not found. Type: conda activate dimsum (see README.md)" >&2; exit 1; }
if [ "${START_STAGE:-1}" -le 2 ]; then   # the adapters are removed at stage 2
# cutadapt before 2.5 ignores the error rate for this kind of adapter (it uses 0.1 instead of 0.2): about a quarter of the reads is lost
cutadapt_version=$(cutadapt --version 2> /dev/null) || { echo "STOP: cutadapt not found. Type: conda activate dimsum (see README.md)" >&2; exit 1; }
[ "$(printf '%s\n' 2.5 "$cutadapt_version" | sort -V | head -n 1)" = 2.5 ] || {
  echo "STOP: cutadapt $cutadapt_version is too old, it would lose reads. Type: pip install cutadapt==2.8 (see README.md)" >&2; exit 1; }
fi

fastqFileDir="${FASTQ_DIR:?set FASTQ_DIR to the folder with the unpacked FASTQ files}"
experimentDesignPath="${DESIGN:-$here/design_table.tsv}"
gzipped=F
cutadapt5First="GAAGAAAACCCCGGTCCGGATATC;required...GCGGCCGCAGAGGGCAGAGGAAGTCT;optional"
cutadapt5Second="AGACTTCCTCTGCCCTCTGCGGCCGC;required...GATATCCGGACCGGGGTTTTCTTC;optional"
cutadaptErrorRate="0.2"
cutadaptMinLength="90"
cutadaptOverlap="3"
outputPath="${OUT:-dimsum_output}"
mkdir -p "$outputPath"
projectName="reporter_screen"
wildtypeSequence="AGCATGCACGAGGAGGCCAAGCGGTTCGAGAAAGACTCAGATCATCCGGACTACTTCATGCCATAACAACATCACCAGCAACAGCAGCAGCAGCATCAGCAGCATCTCAACACGGTGGCAGCCGCTGTG"
barcodeIdentityPath="${BARCODES:-$outputPath/insert_sequences.tsv}"
[ -n "${BARCODES:-}" ] || gzip -dc "$here/insert_sequences.tsv.gz" > "$barcodeIdentityPath"
sequenceType="noncoding"
startStage="${START_STAGE:-1}"   # 1 = reads with adapters (as in ENA); 3 = reads already trimmed by DiMSum
stopStage=5
vsearchMinovlen=10
numCores="${NUM_CORES:-3}"
retainItermediateFiles=T
vsearchMinQual="10"
mutagenesisType="random"
maxSubstitutions=200
indels="all"

DiMSum -i $fastqFileDir -e $experimentDesignPath --vsearchMinQual $vsearchMinQual --retainIntermediateFiles $retainItermediateFiles --vsearchMinovlen $vsearchMinovlen --numCores $numCores --cutadapt5First $cutadapt5First --gzipped $gzipped -\
-cutadapt5Second $cutadapt5Second -a $cutadaptErrorRate --cutadaptMinLength $cutadaptMinLength --cutadaptOverlap $cutadaptOverlap -o $outputPath -p $projectName -w $wildtypeSequence --startStage $startStage --stopStage $stopStage --mutagenes\
isType $mutagenesisType --barcodeIdentityPath $barcodeIdentityPath --sequenceType $sequenceType --maxSubstitutions $maxSubstitutions --indels $indels
