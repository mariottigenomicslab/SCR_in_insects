#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S46 (manuscript layout): SCR-extension length of proteins with SCR peptides, by detection
# (MS only vs MS + Ribo-seq catalogue) and peptide type (covers the stop codon or extension only), conserved vs not.
# Category: figure regeneration for any analysis version (faithful port; plotting only).
#
# Port of final_paper_figures.Rmd l.13280-13391 ("length_detcted_in_ribo_vs_proteomics", caption media-1.pdf p.32).
#   groups   taken from <fig4 panel dir>/fig4A_spectra_per_gene.tsv written by workflow/figures/fig4_panels.R for the
#            same version (one row per protein: x_group = detection class x stop coverage; conserved / non-conserved),
#            i.e. exactly the grouping of main Figure 4A. "Ribo" = gene in the version's catalogue (T3).
#   length   second_orf length from data/inputs/figures/transcript_length_main_second.txt (as in the notebook), mapped
#            to genes via data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv
#   style    violins (trim FALSE, dodge 0.8) + white median points, log10 axis (1/10/100/500), theme_classic(20);
#            bottom dot matrix (MS / Ribo / stop aa) as published. Notebook size 5 x 6 in; print ~3.5 in wide ->
#            minimum 11.4 pt on the canvas (all text >= 16 pt).
# Usage: Rscript --vanilla workflow/figures/suppl/s46_extension_length_page.R <fig4_panel_dir> <out_dir> <tag>
# Outputs (never overwritten): S46_<tag>.pdf/.png, S46_data.tsv, S46_numbers.tsv
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); f4 <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S46_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dp <- read.delim(file.path(f4, "fig4A_spectra_per_gene.tsv"), stringsAsFactors = FALSE)
tl <- read.delim(file.path(WP, "data/inputs/figures/transcript_length_main_second.txt"), header = FALSE, col.names = c("transcript_id", "main_orf", "second_orf"))
cds <- read.delim(file.path(WP, "data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv"), header = FALSE)[, 1:2]
names(cds) <- c("transcript_id", "gene_ID")
tl <- merge(tl, cds, "transcript_id")
LV <- c("Ribo&Prot Stop+", "Ribo&Prot Stop-", "Prot Stop+", "Prot Stop-")
d <- merge(dp, tl[, c("gene_ID", "second_orf")], "gene_ID", all.x = TRUE) %>% rename(length_orf = second_orf) %>%
  mutate(x_group = factor(sub("−", "-", x_group), levels = LV), jungreis_detected = factor(jungreis_detected, levels = c("Conserved", "Non-conserved")))
stopifnot(!anyNA(d$x_group))
num <- d %>% group_by(x_group, jungreis_detected) %>% summarise(n_rows = n(), n_genes = n_distinct(gene_ID), n_missing_length = sum(is.na(length_orf)),
                                                                median_length = median(length_orf, na.rm = TRUE), .groups = "drop")
write.table(num, file.path(out, "S46_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(d, file.path(out, "S46_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- ggplot(d, aes(x = x_group, y = length_orf, fill = jungreis_detected, color = jungreis_detected)) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.8, na.rm = TRUE) +
  geom_point(data = num, aes(y = median_length), position = position_dodge(width = 0.8), size = 3, shape = 21, fill = "white") +
  scale_fill_manual(name = "", values = c("Conserved" = "#1D700f", "Non-conserved" = "grey90"), drop = FALSE) +
  scale_color_manual(name = "", values = c("Conserved" = "#1D700f", "Non-conserved" = "grey50"), drop = FALSE) +
  scale_x_discrete(drop = FALSE) + labs(x = NULL, y = "len (SCR extension)") + theme_classic(base_size = 20) +
  # no group names on the x axis: the dot matrix below identifies each group, as in the published page (media-1.pdf p.32)
  theme(legend.position = "top", axis.text.y = element_text(color = "black"), axis.text.x = element_blank()) +
  scale_y_log10(breaks = c(1, 10, 100, 500), labels = c("1", "10", "100", "500"))
ann <- expand.grid(x_group = factor(LV, levels = LV), row = factor(c("MS", "Ribo", "stop aa"), levels = c("stop aa", "Ribo", "MS"))) %>%
  mutate(on = row == "MS" | (row == "Ribo" & grepl("^Ribo", x_group)) | (row == "stop aa" & grepl("Stop\\+", x_group)))
pa <- ggplot(ann %>% filter(on), aes(x_group, row)) + geom_point(size = 5) + scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
  theme_classic(base_size = 20) + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.text.y = element_text(color = "black", size = 16),
        panel.grid.major.y = element_line(colour = "grey85"))
fig <- p / pa + plot_layout(heights = c(4, 0.8))
ggsave(page, fig, width = 5, height = 6)
ggsave(sub("\\.pdf$", ".png", page), fig, width = 5, height = 6, dpi = 150)
message("S46 written to ", out)
