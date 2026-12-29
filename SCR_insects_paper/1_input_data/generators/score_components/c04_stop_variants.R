#!/usr/bin/env Rscript
# =============================================================================
# C04 - Stop codons altered by genomic variants or RNA editing
#
# Biological purpose
#   Ribo-seq reads covering the "readthrough" region can also appear if, in the sequenced
#   flies, the annotated stop codon is mutated into a sense codon (strain variant, somatic
#   mutation, RNA editing). Such genes mimic SCR and must be flagged.
#
# Mode: FAITHFUL REPRODUCTION of the user's as-run code (supplied 2026-11-26).
#   Variant calling itself (bcftools mpileup | call -mv on the 80 Ribo-seq BAMs, restricted to
#   canonical stop codons) was done upstream; its VCF is the input here.
#   Faithful behaviours kept (documented in OQ37):
#     - only the first character of ALT is substituted (multi-allelic ALT -> first allele)
#     - variants whose position is not inside the stop codon must not occur (checked; stop otherwise)
#
# Inputs : VCF (QUAL filter applied here), BED of canonical stop codons (one transcript per gene),
#          table of stop codon sequences per transcript, transcript->gene table
# Outputs: results/shared/c04_stop_variants/stop_variants_all.tsv   every QUAL>20 call with reconstructed codon
#          results/shared/c04_stop_variants/stop_to_sense_genes.tsv  genes whose stop becomes a sense codon
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("config/paths.R")
# release generator: the output folder can be set with GEN_OUT
out <- Sys.getenv("GEN_OUT", unset = PATHS$out_c04); dir.create(out, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

vcf <- read.table(PATHS$stop_variant_calls, quote = "\"", stringsAsFactors = FALSE)
n_samples <- ncol(vcf) - 9
log_msg("VCF records: ", nrow(vcf), "; sample columns: ", n_samples)
colnames(vcf) <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", paste0("Sample_", seq_len(n_samples)))
vcf <- vcf %>% separate(INFO, c("trash", "gene_ID"), sep = "GENE=")
vcf <- vcf[vcf$QUAL > 20, ]
log_msg("QUAL > 20: ", nrow(vcf), " records in ", length(unique(vcf$gene_ID)), " genes")

bed <- read.delim(PATHS$stop_codon_bed, header = FALSE, stringsAsFactors = FALSE)[, c(1:4, 6)]
colnames(bed) <- c("chromosome", "start", "end", "gene_ID", "strand")      # BED: 0-based start
vcf <- merge(bed, vcf, "gene_ID", all.y = TRUE)

gene_tab <- read.delim(PATHS$transcript_gene_table, header = FALSE)
colnames(gene_tab) <- c("transcript_id", "gene_ID", "length_main_orf")
stops <- read.delim(PATHS$transcript_stop_codons, header = FALSE)
colnames(stops) <- c("transcript_id", "stop_codon", "nt_after", "nt_before", "6nt_context")
stops <- merge(stops, gene_tab, "transcript_id")
vcf <- merge(vcf, stops[, c("gene_ID", "stop_codon")], "gene_ID", all.x = TRUE)

revcomp <- function(s) paste(rev(chartr("ACGT", "TGCA", strsplit(s, NULL)[[1]])), collapse = "")
# Reconstruct the codon carrying the ALT base. Coordinates are genomic (+ strand); for - strand
# genes the transcript-oriented codon is reverse-complemented, edited, and reverse-complemented back.
new_codon <- function(start, end, codon, pos, alt, strand) {
  idx <- match(pos, (start + 1):end)
  if (is.na(idx)) stop("Variant at ", pos, " not inside stop codon ", start + 1, "-", end)
  if (strand == "+") { substr(codon, idx, idx) <- alt; return(codon) }
  rc <- revcomp(codon); substr(rc, idx, idx) <- alt; revcomp(rc)
}
vcf$multi_char_ALT <- nchar(vcf$ALT) > 1 | nchar(vcf$REF) > 1
if (any(vcf$multi_char_ALT)) log_msg("WARNING: ", sum(vcf$multi_char_ALT), " records with multi-allelic/indel ALT (first base used, as originally)")
vcf$new_stop <- mapply(new_codon, vcf$start, vcf$end, vcf$stop_codon, vcf$POS, vcf$ALT, vcf$strand)
vcf$distance <- mapply(function(a, b) sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]]), vcf$stop_codon, vcf$new_stop)
vcf$positions <- mapply(function(a, b) paste(which(strsplit(a, "")[[1]] != strsplit(b, "")[[1]]), collapse = ","), vcf$stop_codon, vcf$new_stop)
vcf <- vcf[vcf$distance != 0, ]
vcf$class <- ifelse(vcf$new_stop %in% c("TAG", "TAA", "TGA"), "stop_to_stop", "stop_to_sense")

keep <- c("gene_ID", "chromosome", "start", "end", "strand", "POS", "REF", "ALT", "QUAL", "stop_codon", "new_stop", "positions", "class", "multi_char_ALT")
write.table(vcf[, keep], file.path(out, "stop_variants_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sense <- vcf[vcf$class == "stop_to_sense", keep]
write.table(sense, file.path(out, "stop_to_sense_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("Genes with stop->stop: ", length(unique(vcf$gene_ID[vcf$class == "stop_to_stop"])),
        "; stop->sense: ", length(unique(sense$gene_ID)))
