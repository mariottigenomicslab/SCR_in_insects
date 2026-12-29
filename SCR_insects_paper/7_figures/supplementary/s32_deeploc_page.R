#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S32 (manuscript layout): predicted localisation shifts (DeepLoc2) between canonical and SCR-
# extended isoforms of catalogue genes, tiers 1-2 vs tiers 3-4 (alluvial plot).
# Category: figure regeneration for any analysis version (faithful port; DeepLoc2 predictions reused, not rerun).
#
# Port of final_paper_figures.Rmd l.5895-6170 ('SuppFigure.XXX.localizations_new', caption media-1.pdf p.19).
#   inputs   data/inputs/suppl_figs/deeploc_main_results_20260408-200741.csv (canonical) and
#            deeploc_main_second_selected_all_chunks_version2.csv (canonical + extension), genome-wide (10,540 genes);
#            copied 2026-12-03, md5 in reports/suppl_figures_V05/input_checksums.md5
#   change   a gene counts as shifted if (any localisation probability changes by > 0.3 AND the top localisation differs
#            AND either top probability > 0.7) OR (signal peptides differ / appear AND extended top probability > 0.7 AND
#            top localisation differs) - notebook filter verbatim; Plastid excluded
#   groups   inner join with the run's T3 (all candidates, conserved included): tiers 1-2 vs 3-4 (15-point score 12/8/4,
#            or T3 tier_group when it carries score_max)
#   style    ggalluvial alluvium + stratum, flow counts, facet by tier group, theme_classic(20); notebook 16 x 10 in;
#            print 6.7 in -> min 19.1 pt: stratum/flow labels 6.8 mm (19.3 pt), axis text >= 25 pt.
# Usage: Rscript --vanilla workflow/figures/suppl/s32_deeploc_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S32_<tag>.pdf/.png, S32_changed_localizations.tsv, S32_numbers.tsv
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggalluvial) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S32_", tag, ".pdf"))
if (file.exists(page)) stop("exists, refusing to overwrite: ", page)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
sc <- sc[sc$how_many_models_predicted != 0, ]
D <- file.path(WP, "data/inputs/suppl_figs/")
m <- read.csv(paste0(D, "deeploc_main_results_20260408-200741.csv"))
e <- read.csv(paste0(D, "deeploc_main_second_selected_all_chunks_version2.csv"))
x <- merge(m, e, by = "Protein_ID", suffixes = c("_canonical", "_extended"))
L <- c("Cytoplasm", "Nucleus", "Extracellular", "Cell.membrane", "Mitochondrion", "Endoplasmic.reticulum", "Lysosome.Vacuole", "Golgi.apparatus", "Peroxisome")
for (l in L) x[[paste0(l, "_changed")]] <- !is.na(x[[paste0(l, "_canonical")]]) & !is.na(x[[paste0(l, "_extended")]]) &
  abs(x[[paste0(l, "_canonical")]] - x[[paste0(l, "_extended")]]) > 0.3
cc <- paste0(L, "_canonical"); ec <- paste0(L, "_extended")
x$max_canonical_localization <- L[apply(x[, cc], 1, which.max)]; x$max_canonical_localization_value <- apply(x[, cc], 1, max, na.rm = TRUE)
x$max_extended_localization <- L[apply(x[, ec], 1, which.max)]; x$max_extended_localization_value <- apply(x[, ec], 1, max, na.rm = TRUE)
ch <- x %>% filter((if_any(ends_with("_changed"), ~ . == TRUE) & max_canonical_localization != max_extended_localization &
                      (max_canonical_localization_value > 0.7 | max_extended_localization_value > 0.7)) |
                     (((Signals_extended != Signals_canonical) | (Signals_extended != "" & Signals_canonical == "")) &
                        max_extended_localization_value > 0.7 & max_extended_localization != max_canonical_localization)) %>%
  separate(Protein_ID, into = c("gene_ID", "transcript_id"), sep = "__", remove = FALSE)
ch <- merge(ch, sc[, c("gene_ID", "tier_group")], "gene_ID")
ch <- ch[ch$Localizations_canonical != "Plastid" & ch$Localizations_extended != "Plastid", ]
ch$tier_group2 <- recode(ch$tier_group, tier1 = "tier1-2", tier2 = "tier1-2", tier3 = "tier3-4", tier4 = "tier3-4")
write.table(ch[, c("gene_ID", "transcript_id", "tier_group", "tier_group2", "max_canonical_localization", "max_canonical_localization_value",
                   "max_extended_localization", "max_extended_localization_value", "Signals_canonical", "Signals_extended")],
            file.path(out, "S32_changed_localizations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
lab <- c("Cell.membrane" = "Membrane", "Cytoplasm" = "Cytoplasm", "Endoplasmic.reticulum" = "ER", "Extracellular" = "Extracellular",
         "Golgi.apparatus" = "Golgi", "Lysosome.Vacuole" = "Lysosome", "Mitochondrion" = "Mitoch.", "Nucleus" = "Nucleus", "Peroxisome" = "Peroxisome")
pd <- ch %>% count(max_canonical_localization, max_extended_localization, tier_group2, name = "n") %>%
  mutate(max_canonical_localization = lab[max_canonical_localization], max_extended_localization = lab[max_extended_localization])
num <- ch %>% count(tier_group2, name = "n_genes_shifted") %>% left_join(
  sc %>% mutate(tier_group2 = recode(tier_group, tier1 = "tier1-2", tier2 = "tier1-2", tier3 = "tier3-4", tier4 = "tier3-4")) %>% count(tier_group2, name = "n_catalogue"),
  by = "tier_group2") %>% mutate(pct = round(100 * n_genes_shifted / n_catalogue, 2))
write.table(num, file.path(out, "S32_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
loc_cols <- c("Cytoplasm" = "#F06A67", "ER" = "#C98500", "Extracellular" = "#8EAD00", "Golgi" = "#22B52B", "Lysosome" = "#22B38A",
              "Membrane" = "#27B4E2", "Mitoch." = "#5B88E5", "Nucleus" = "#C45AE8", "Peroxisome" = "#E34BC3")
p <- ggplot(pd, aes(axis1 = max_canonical_localization, axis2 = max_extended_localization, y = n)) + facet_wrap(~tier_group2) +
  geom_alluvium(aes(fill = max_canonical_localization), width = 0.36, alpha = 0.8, discern = FALSE) +
  geom_stratum(aes(fill = after_stat(stratum)), width = 0.4, discern = FALSE) +   # notebook 0.25: labels overflow at >= 8 pt
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 6.4) +
  geom_text(stat = "flow", aes(label = n), nudge_x = -0.23, size = 6.8, color = "white", check_overlap = TRUE, discern = FALSE) +
  geom_text(stat = "flow", aes(label = n), nudge_x = 0.23, size = 6.8, color = "white", check_overlap = TRUE, discern = FALSE) +
  scale_x_discrete(limits = c("Canonical", "SCR"), expand = c(.08, .08)) + scale_fill_manual(values = loc_cols) +
  labs(x = NULL, y = "Number of genes", fill = "Location") + theme_classic(base_size = 20) +
  theme(legend.position = "none", strip.text = element_text(size = 25), axis.title.y = element_text(size = 25),
        axis.text.y = element_text(size = 25), axis.text.x = element_text(size = 25, colour = "black"))
ggsave(page, p, width = 16, height = 10)
ggsave(sub("\\.pdf$", ".png", page), p, width = 16, height = 10, dpi = 120)
message("S32 written to ", out)
