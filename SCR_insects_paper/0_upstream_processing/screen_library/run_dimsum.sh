#!/usr/bin/env bash
# =============================================================================
# Count the reads of the reporter screen with DiMSum 1.3 (quality check, removing the adapters, merging the read pairs,
# finding each insert, counting). The authors' settings, with the folders as variables.
# Approach: Toledano et al. 2024, https://doi.org/10.1038/s41588-024-01878-5
#
#   FASTQ_DIR=<reads> DESIGN=<design table> BARCODES=<insert sequences> bash run_dimsum.sh
#
# The result is the table of counts per insert and sample, which step 5 of the pipeline reads
# (1_input_data/metadata/T9_inputs.tsv.gz). DiMSum: https://github.com/lehner-lab/DiMSum
# =============================================================================
set -euo pipefail

fastqFileDir="${FASTQ_DIR:?set FASTQ_DIR to the folder with the unpacked FASTQ files}"
experimentDesignPath="${DESIGN:?set DESIGN to the experiment design table}"
gzipped=F
cutadapt5First="GAAGAAAACCCCGGTCCGGATATC;required...GCGGCCGCAGAGGGCAGAGGAAGTCT;optional"
cutadapt5Second="AGACTTCCTCTGCCCTCTGCGGCCGC;required...GATATCCGGACCGGGGTTTTCTTC;optional"
cutadaptErrorRate="0.2"
cutadaptMinLength="90"
cutadaptOverlap="3"
outputPath="${OUT:-dimsum_output}"
projectName="dimsum_diseasePTC"
wildtypeSequence="AGCATGCACGAGGAGGCCAAGCGGTTCGAGAAAGACTCAGATCATCCGGACTACTTCATGCCATAACAACATCACCAGCAACAGCAGCAGCAGCATCAGCAGCATCTCAACACGGTGGCAGCCGCTGTG"
barcodeIdentityPath="${BARCODES:?set BARCODES to the table of insert sequences}"
sequenceType="noncoding"
startStage="${START_STAGE:-1}"   # 1 = reads with adapters (as in ENA); 3 = reads already trimmed by DiMSum
stopStage=5
vsearchMinovlen=10
numCores=12
retainItermediateFiles=T
vsearchMinQual="10"
mutagenesisType="random"
maxSubstitutions=200
indels="all"

DiMSum -i $fastqFileDir -e $experimentDesignPath --vsearchMinQual $vsearchMinQual --retainIntermediateFiles $retainItermediateFiles --vsearchMinovlen $vsearchMinovlen --numCores $numCores --cutadapt5First $cutadapt5First --gzipped $gzipped -\
-cutadapt5Second $cutadapt5Second -a $cutadaptErrorRate --cutadaptMinLength $cutadaptMinLength --cutadaptOverlap $cutadaptOverlap -o $outputPath -p $projectName -w $wildtypeSequence --startStage $startStage --stopStage $stopStage --mutagenes\
isType $mutagenesisType --barcodeIdentityPath $barcodeIdentityPath --sequenceType $sequenceType --maxSubstitutions $maxSubstitutions --indels $indels
