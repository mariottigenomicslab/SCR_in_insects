#!/usr/bin/env Rscript
# RELEASE COPY of workflow/figures/suppl_wetlab/l70_s39_sequences.R (working project). Change: paths are arguments
#   (data folder of script 1, confidence icons, output folder); the analysis code is unchanged (behaviour-preserving refactor).
# =============================================================================
# Supplementary Figure S51 - step 70: sequences to fold (processing only; folding + drawing: l80_s39_rnafold.sh).
# Category: bioRxiv v1 original analysis (screen hits). Change class: RECONSTRUCTION from the legend (no original code
#   found in the authors' script folders, 2026-12-04).
# Legend: "structure prediction was performed using sequences extending from 6 nt upstream of the stop codon onward.
#   Stop codons are highlighted by red squares." Published genes: Adgf-A, nAChRa1, yem, bi, unc80, Dark, mIF3, tadr.
# Choices (Likely, not confirmed): the insert = D. melanogaster (dm6) insert with the native stop codon of the same
#   structure as Suppl. Figs S40/S41 (config/suppl_wetlab/s27_s28_confidence.tsv); sequence = T9 nt_seq from 6 nt
#   upstream of the stop codon to the end of the insert (stop at 0-based current_stop_codon_index), DNA -> RNA.
# Output: results/suppl_wetlab/rnafold/S51_sequences.fa (+ .tsv with the stop position in the folded sequence = 7..9).
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 13_suppl_s51_sequences.R <data_dir> <s27_s28_confidence.tsv> <out_dir>")
out <- args[3]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
T9 <- read.delim(file.path(args[1], "T9_screen.tsv.gz"), colClasses = c(structure_id = "character"))
cf <- read.delim(args[2], comment.char = "#", colClasses = c(structure_id = "character")) %>%
  distinct(symbol, structure_id) %>% filter(symbol != "CG6282")                       # CG6282 is not in the published S51
S <- T9 %>% filter(structure_id %in% cf$structure_id, species == "dm6") %>%
  group_by(structure_id) %>% mutate(native = na.omit(wt_dm6_stop)[1]) %>% ungroup() %>%
  filter(stop_codon == native) %>% left_join(cf, by = "structure_id") %>%
  mutate(i = current_stop_codon_index, seq = chartr("T", "U", substr(nt_seq, i - 5, nchar(nt_seq))),
         stop_check = substr(seq, 7, 9) == chartr("T", "U", stop_codon))
stopifnot(nrow(S) == nrow(cf), all(S$stop_check))
S <- S %>% arrange(match(symbol, c("Adgf-A", "nAChRa1", "yem", "bi", "unc80", "Dark", "mIF3", "tadr")))
write.table(S %>% select(symbol, structure_id, nt_seq_id, stop_codon, insert_length = nt_seq, seq) %>%
              mutate(insert_length = nchar(insert_length), folded_length = nchar(seq)),
            file.path(out, "S51_sequences.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste0(">", S$symbol, "_", S$structure_id, "\n", S$seq), file.path(out, "S51_sequences.fa"))
cat("wrote", nrow(S), "sequences; lengths", paste(nchar(S$seq), collapse = ","), "\n")
