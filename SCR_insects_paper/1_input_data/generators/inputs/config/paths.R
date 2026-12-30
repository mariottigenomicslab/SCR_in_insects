# Input files of the generator scripts in ../score_components/ (they read this file as "config/paths.R").
# SCR_ROOT is the folder of the downloaded author inputs (1_input_data/source); make_computed_inputs.sh sets it.
SCR_ROOT <- normalizePath(Sys.getenv("SCR_ROOT", unset = "../../source"))
p <- function(...) file.path(SCR_ROOT, ...)
PATHS <- list(
  out_c04 = "results_c04", out_c18 = "results_c18",   # used only if GEN_OUT is not set
  stop_variant_calls     = "stop_codon_variant_calls.vcf.gz",
  stop_codon_bed         = "main_orf_stop_codon.bed.gz",
  transcript_stop_codons = "transcripts_stop_codons.txt.gz",
  features_all           = "coverage_all_genes.tsv.gz",
  features_ultrastop     = "coverage_ultrastop.tsv.gz",
  transcript_gene_table  = p("data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv"))
