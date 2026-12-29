# RELEASE COPY of workflow/fig3_screen_luciferase/13_motif_caryy.R (working project). Change: paths are arguments
#   (data folder, stats folder); the analysis code is unchanged (behaviour-preserving refactor).
# 13_motif_caryy.R - CARYY motif at stop +4..+8: active vs inactive screen genes (OQ19)
#
# Category: analysis of the revised paper (R04). Faithful reproduction of the revision numbers.
# Inputs (written by 00_extract_tables.R and 11_screen_nbglm_asrun.R):
#   results/fig3_screen_luciferase/data/T9_screen.tsv.gz
#   results/fig3_screen_luciferase/stats/codon_rt_analysis_asrun.tsv
#   results/fig3_screen_luciferase/stats/screen_hits_asrun.tsv
# Definitions:
#   tested elements = non-control structures with a mediumVSlow2 p-value in both replicates (1,095; MS "sufficient coverage")
#   active gene     = gene with >= 1 screen hit (FDR < 0.1, log2 median FC > 0, both replicates; T9 p-values, theta fixed)
#   motif           = dm6 insert has C A [AG] [CT] [CT] at positions +4..+8 (stop codon = +1..+3); a gene has the motif
#                     if any of its tested elements has it (all elements of a gene share the native stop context)
# Output: results/fig3_screen_luciferase/stats/motif_caryy_gene_counts.tsv (2 x 2 table + Fisher p)
# Run:    R_LIBS_USER=$PWD/environments/R-lib/4.5 Rscript --vanilla workflow/fig3_screen_luciferase/13_motif_caryy.R
suppressMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 4_caryy_motif.R <data_dir> <stats_dir>")
st <- args[2]
r  <- read.delim(file.path(st, "codon_rt_analysis_asrun.tsv"))
h  <- read.delim(file.path(st, "screen_hits_asrun.tsv")) %>% filter(comp == "mediumVSlow2", p_form == "fdr_theta_fixed")
T9 <- read.delim(file.path(args[1], "T9_screen.tsv.gz"), stringsAsFactors = FALSE)

ctrl   <- unique(T9$structure_id[T9$is_control != "no"])
tested <- r %>% filter(comp == "mediumVSlow2") %>% group_by(structure_id) %>%
  summarise(ok = n() == 2 & all(!is.na(p_theta_fixed)), .groups = "drop") %>%
  filter(ok, !structure_id %in% ctrl) %>% pull(structure_id)

el <- T9 %>% filter(structure_id %in% tested, species == "dm6") %>%
  mutate(i = current_stop_codon_index,                       # 0-based: stop = nt i+1..i+3
         stop = substr(nt_seq, i + 1, i + 3), ctx = substr(nt_seq, i + 4, i + 8))
stopifnot(all(el$stop %in% c("TAA", "TAG", "TGA")))
el <- el %>% group_by(structure_id, gene_ID) %>%
  summarise(n_ctx = n_distinct(ctx), ctx = first(ctx), .groups = "drop")
stopifnot(all(el$n_ctx == 1))                                # context identical across a structure's dm6 inserts

gene <- el %>% mutate(caryy = grepl("^CA[AG][CT][CT]$", ctx), hit = structure_id %in% h$structure_id) %>%
  group_by(gene_ID) %>% summarise(active = any(hit), caryy = any(caryy), .groups = "drop")
tb <- table(active = gene$active, caryy = gene$caryy)
ft <- fisher.test(tb)
out <- data.frame(group = c("active", "inactive"),
                  genes = c(sum(gene$active), sum(!gene$active)),
                  caryy = c(tb["TRUE", "TRUE"], tb["FALSE", "TRUE"]),
                  fisher_p = signif(ft$p.value, 3), odds_ratio = signif(unname(ft$estimate), 3),
                  elements_tested = length(tested), genes_tested = nrow(gene))
write.table(out, file.path(st, "motif_caryy_gene_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out)
