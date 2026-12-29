#!/usr/bin/env Rscript
# =============================================================================
# Figure 2 panels - "Signatures of SCR in insects" (data + ggplot objects for the exact-layout renderer)
#
# Ported from final_paper_figures.Rmd (readthrough_insects/R/Readthrough_project); the published version of each panel
# is the one matching figure2_another_colors_version6_in_a4_frame.pdf (= preprint Figure 2). Source lines per panel are
# given in each section. Tiers: from the scored table of a run (published: T3/version5, tiers >= 12 / 8 / 4; R2: the
# table's tier_group). "non SCR" = all other genes of the sequence table (as originally; includes ultrastop genes).
#
# Usage: Rscript --vanilla workflow/figures/fig2_panels.R <run dir> <out dir> <ultrastop features table>
#   <run dir>/c06_scoring/scored_candidates_T3.tsv
# Inputs (data/inputs/figures): table_for_r_with_all_sequences_with_more_info.tsv, ...
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(stringr); library(ggplot2) })
args <- commandArgs(TRUE); stopifnot(length(args) >= 2)
run <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
ultra_tids <- if (length(args) >= 3) unique(read.delim(args[3])$transcript_id) else character(0)
suppressPackageStartupMessages(library(ggsignif))
TIER_COLS <- c("tier1" = "#5e3c99", "tier2" = "#b2abd2", "tier3" = "#fdb863", "tier4" = "#e66101", "non\nSCR" = "grey")   # Rmd l.2453
FIG <- file.path(WP, "data/inputs/figures")
w <- function(x, f) {   # tables: line breaks in labels ("non\nSCR") -> space, so each record stays on one line
  x <- as.data.frame(x); for (cn in names(x)) if (is.character(x[[cn]]) || is.factor(x[[cn]])) x[[cn]] <- gsub("\n", " ", as.character(x[[cn]]))
  write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }
panels <- list()

# ---- tiers (Rmd l.66-79: version5, models >= 1) ----
sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
sc <- sc[sc$how_many_models_predicted != 0, ]
revised <- ("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc))))   # R2/R3: tiers from the table
if (!revised) sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2",
                                            sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
tiers <- sc[, c("gene_ID", "tier_group", "final_score")]
TIER_LEVELS <- c("tier1", "tier2", "tier3", "tier4", "non\nSCR")

# ---- sequence table (Rmd l.1281-1289) ----
seqt <- read.delim(file.path(FIG, "table_for_r_with_all_sequences_with_more_info.tsv"))
seqt <- seqt %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
table_nt <- merge(seqt, tiers, "gene_ID", all.x = TRUE) %>%
  mutate(tier_group = case_when(is.na(tier_group) ~ "non\nSCR", TRUE ~ tier_group))

# ================= A: stop codon usage per tier (Rmd l.1292-1432, plot_stopcodon_percentage_per_tier) =================
stop_tbl <- table_nt %>% dplyr::select(gene_ID, transcript_id, region, rna_seq, tier_group, final_score) %>%
  mutate(stop_codon = str_sub(rna_seq, -3, -1)) %>% dplyr::select(-rna_seq) %>%
  pivot_wider(names_from = region, values_from = stop_codon, names_prefix = "stop_") %>%
  dplyr::rename(stop_codon_main = stop_main_orf, stop_codon_second = stop_second_orf) %>%
  dplyr::select(gene_ID, transcript_id, stop_codon_main, stop_codon_second, tier_group, final_score)
stop_tbl <- stop_tbl[stop_tbl$stop_codon_second %in% c("TAG", "TAA", "TGA"), ]
dA <- stop_tbl %>% pivot_longer(cols = c("stop_codon_main", "stop_codon_second"), names_to = c("metric", "orf"),
                                names_pattern = "(.+)[\\._](main|second)$", values_to = "category") %>%
  mutate(tier_group = factor(tier_group, levels = TIER_LEVELS)) %>%
  group_by(tier_group, orf, category) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(tier_group, orf) %>% mutate(perc = 100 * n / sum(n)) %>% ungroup() %>% filter(!is.na(perc), is.finite(perc)) %>%
  mutate(orf = ifelse(orf == "main", "1st stop", "2nd stop"))
w(dA, "fig2A_data.tsv")
panels$A <- ggplot(dA, aes(x = tier_group, y = perc, fill = category)) +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "#5e3c99", alpha = 0.7) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = -Inf, ymax = Inf, fill = "#b2abd2", alpha = 0.7) +
  annotate("rect", xmin = 2.5, xmax = 3.5, ymin = -Inf, ymax = Inf, fill = "#fdb863", alpha = 0.7) +
  annotate("rect", xmin = 3.5, xmax = 4.5, ymin = -Inf, ymax = Inf, fill = "#e66101", alpha = 0.7) +
  annotate("rect", xmin = 4.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.7) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3, position = "dodge") +
  scale_fill_manual(values = c("TAA" = "white", "TAG" = "grey", "TGA" = "black")) +
  labs(x = "", y = "%") + facet_grid(rows = vars(orf)) + coord_cartesian(ylim = c(0, max(dA$perc) * 1.12)) +
  theme_classic(base_size = 24) +
  theme(strip.background = element_rect(fill = "white", color = "black"), panel.spacing = unit(0.5, "lines"),
        axis.line = element_line(color = "black", linewidth = 0.3), legend.position = "top", plot.margin = margin(5, 5, 5, 5))

# ================= E: lengths of canonical 3'UTR and SCR extension (Rmd l.4563-4656, "length_all_regions_plot_fix_scale") =================
comparisons <- list(c("tier1", "non\nSCR"), c("tier2", "non\nSCR"), c("tier3", "non\nSCR"), c("tier4", "non\nSCR"))
utr3 <- read.table(file.path(WP, "data/inputs/curated_repo/tables/3utrs_length"), quote = "\"", comment.char = ""); colnames(utr3) <- c("length_three_utr", "transcript_id")
utr5 <- read.table(file.path(WP, "data/inputs/curated_repo/tables/5utrs_length"), quote = "\"", comment.char = ""); colnames(utr5) <- c("length_five_utr", "transcript_id")
ext <- read.delim(file.path(run, "c05_ml/extension_lengths.tsv")); colnames(ext) <- c("transcript_id", "second_orf_length")
ul <- merge(merge(utr5, utr3, "transcript_id", all = TRUE), ext, "transcript_id", all = TRUE)
tid_tier <- setNames(sc$tier_group, sc$transcript_id)
ul$category <- ifelse(ul$transcript_id %in% names(tid_tier), tid_tier[ul$transcript_id], ifelse(ul$transcript_id %in% ultra_tids, "Ultra\nstop", "non\nSCR"))
ul <- ul[!is.na(ul$second_orf_length), ]; ul$distance_from_polya <- ul$length_three_utr - ul$second_orf_length; ul <- ul[ul$distance_from_polya > 0, ]
cds_tab <- read.delim(file.path(WP, "data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv"), header = FALSE)[, 1:3]
colnames(cds_tab) <- c("transcript_id", "gene_ID", "canonical_orf_length"); ul <- merge(ul, cds_tab, "transcript_id")
dE <- ul %>% pivot_longer(cols = c(length_three_utr, second_orf_length), names_to = "utr_type", values_to = "utr_length") %>%
  mutate(group = ifelse(utr_type == "length_three_utr", "Canonical 3UTR", "SCR extension")) %>%
  filter(!is.na(category), category != "Ultra\nstop") %>%
  mutate(category = factor(category, levels = TIER_LEVELS), group = factor(group, levels = c("Canonical 3UTR", "SCR extension"))) %>% filter(!is.na(category))
w(dE[, c("transcript_id", "category", "group", "utr_length")], "fig2E_data.tsv")
panels$E <- ggplot(dE, aes(x = category, y = utr_length, fill = category, color = category)) +
  scale_fill_manual(values = TIER_COLS) + scale_color_manual(values = TIER_COLS) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(aes(fill = category), width = 0.5, outlier.shape = NA, alpha = 0.9, linewidth = 0.8, color = "black") +
  facet_wrap(~group, ncol = 3) + theme_classic(base_size = 20) + theme(legend.position = "none") + ylab("length (nt)") +
  scale_y_log10(breaks = 10^(1:5), labels = function(x) parse(text = paste0("10^", log10(x)))) + xlab("") +
  geom_signif(comparisons = comparisons, map_signif_level = TRUE, test = wilcox.test, tip_length = 0.01, colour = "black", textsize = 4, step = 0.1)

# ================= F: GC content of canonical CDS and SCR extension (Rmd l.4784-4849, "GC_content_plot") =================
bgm <- read.delim(file.path(FIG, "info_about_metrics_background2.tsv")) %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
gct <- merge(bgm[, c("gene_ID", "gc_main", "gc_second", "transcript_id")], tiers[, c("tier_group", "gene_ID")], "gene_ID", all.x = TRUE) %>%
  mutate(tier_group = ifelse(is.na(tier_group), "non\nSCR", tier_group))
dF <- gct %>% pivot_longer(cols = c(gc_main, gc_second), names_to = "orf", values_to = "gc") %>%
  mutate(group = ifelse(orf == "gc_main", "Canonical ORF", "SCR extension"), tier_group = factor(tier_group, levels = TIER_LEVELS))
w(dF[, c("gene_ID", "tier_group", "group", "gc")], "fig2F_data.tsv")
panels$F <- ggplot(dF, aes(x = tier_group, y = gc, fill = tier_group, color = tier_group)) +
  scale_fill_manual(values = TIER_COLS) + scale_color_manual(values = TIER_COLS) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(aes(fill = tier_group), width = 0.5, outlier.shape = NA, alpha = 0.9, linewidth = 0.8, color = "black") +
  facet_wrap(~group) + theme_classic(base_size = 20) +
  theme(legend.position = "none", strip.text = element_text(size = 20), axis.text = element_text(size = 20), axis.title = element_text(size = 20)) +
  ylab("GC%") + xlab("") +
  geom_signif(comparisons = comparisons, map_signif_level = TRUE, test = wilcox.test, tip_length = 0.01, colour = "black", textsize = 4, step = 0.1)

# ================= H: median AIUPred disorder of canonical CDS and SCR extension (Rmd l.6600-6666, p2 "AiUPred_median_disorder_by_tier") =================
aip <- read.delim(file.path(FIG, "AiUPred_summary.tsv")); colnames(aip)[1] <- "gene_ID"
aip <- merge(aip, tiers[, c("gene_ID", "tier_group")], all.x = TRUE) %>%
  mutate(final_score_group = factor(ifelse(is.na(tier_group), "non\nSCR", tier_group), levels = TIER_LEVELS),
         ORF_Type = factor(ifelse(ORF_Type == "main", "Canonical ORF", ifelse(ORF_Type == "second", "SCR extension", ORF_Type)), levels = c("Canonical ORF", "SCR extension")))
w(aip[, c("gene_ID", "final_score_group", "ORF_Type", "median_disorder")], "fig2H_data.tsv")
panels$H <- ggplot(aip, aes(x = final_score_group, y = median_disorder, fill = final_score_group, color = final_score_group)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, alpha = 0.9, linewidth = 0.8, position = position_dodge2(width = 0.3), color = "black") +
  scale_fill_manual(values = TIER_COLS) + scale_color_manual(values = TIER_COLS) + facet_wrap(~ORF_Type, ncol = 2) + labs(x = NULL, y = "Median disorder score") +
  geom_signif(comparisons = comparisons, map_signif_level = TRUE, test = wilcox.test, tip_length = 0.01, colour = "black", textsize = 4, step = 0.1) +
  theme_classic(base_size = 20) + theme(legend.position = "none", strip.text = element_text(size = 20), axis.text = element_text(size = 20), axis.title = element_text(size = 20))

# ================= I / J: mean protein / nucleotide identity around the stop (Rmd l.5266-5488, plot_prot / plot_nt) =================
cm <- read.delim(file.path(FIG, "info_about_positions_main_with_gaps.tsv"), stringsAsFactors = FALSE)
cs <- read.delim(file.path(FIG, "info_about_positions_second_with_gaps.tsv"), stringsAsFactors = FALSE)
cu <- read.delim(file.path(FIG, "info_about_positions_3UTR_with_gaps.tsv"), stringsAsFactors = FALSE)
colnames(cu)[colnames(cu) != "gene_ID"] <- paste0(colnames(cu)[colnames(cu) != "gene_ID"], ".three_utr")
cons <- merge(merge(cm, cs, "gene_ID", suffixes = c(".main", ".second")), cu, "gene_ID")
cons <- merge(cons, sc[, c("transcript_id", "gene_ID", "CAI_main", "CAI_second", "tier_group")], "gene_ID", all.x = TRUE)
cons <- cons[, colSums(!is.na(cons)) > 0] %>% mutate(tier_group = ifelse(is.na(tier_group), "non\nSCR", tier_group))
identity_profile <- function(prefix, shift_downstream) {
  grab <- function(sfx, region, sign) {
    cols <- grep(paste0("^", prefix, "_pos_\\.[0-9]+\\.", sfx, "$"), colnames(cons), value = TRUE)
    cons %>% dplyr::select(gene_ID, tier_group, all_of(cols)) %>% pivot_longer(-c(gene_ID, tier_group), names_to = "position", values_to = "v") %>%
      mutate(position = sign * as.numeric(str_extract(position, "[0-9]+")), region = region)
  }
  d <- bind_rows(grab("main", "Canonical ORF", -1), grab("three_utr", "Canonical 3UTR", 1))
  if (shift_downstream) d <- d %>% mutate(position = ifelse(position >= 0, position + 4, position))
  d %>% group_by(tier_group, position, region) %>% summarise(median_identity = mean(v, na.rm = TRUE), .groups = "drop") %>%
    mutate(tier_group = factor(tier_group, levels = TIER_LEVELS), region = factor(region, levels = c("Canonical ORF", "Canonical 3UTR")))
}
line_panel <- function(d, ylab) ggplot(d, aes(x = position, y = median_identity, color = tier_group, group = interaction(tier_group, region))) +
  geom_line(linewidth = 1.5, alpha = 1) + facet_wrap(~region, scales = "free_x") + scale_color_manual(values = TIER_COLS) +
  theme_classic(base_size = 20) + labs(x = "Position relative to stop codon", y = ylab)
dI <- identity_profile("aa_id", FALSE); dJ <- identity_profile("nt_id", TRUE)
w(dI, "fig2I_data.tsv"); w(dJ, "fig2J_data.tsv")
panels$I <- line_panel(dI, "Mean nucleotide identity"); panels$J <- line_panel(dJ, "Mean nucleotide identity")

# ================= K / L: conserved RNA structures (Rmd l.7372-7559 "percentage_of_genes_with_secondary_strcutures", l.8222-8467 "%of_nt_structured_near_stop") =================
# RNAz windows (custom gtf; validated: published K counts 227/634/622/67/3842 reproduced exactly with this file)
aw <- read.delim(file.path(FIG, "RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf"), header = FALSE, stringsAsFactors = FALSE) %>%
  separate(V9, c("V10", "V11", "V12", "V13", "V14", "V15", "V16", "V17"), sep = " ")
colnames(aw)[10] <- "gene_ID"; aw$gene_ID <- gsub(";", "", aw$gene_ID); colnames(aw)[14] <- "RNAZ_score"; aw$RNAZ_score <- as.numeric(gsub(";", "", aw$RNAZ_score))
aw <- aw[, c(1, 4, 5, 12, 14)]; colnames(aw) <- c("gene_ID", "start_str", "stop_str", "transcript_id", "RNAZ_score"); aw$transcript_id <- gsub(";", "", aw$transcript_id)
aw <- merge(aw, tiers[, c("gene_ID", "tier_group")], all = TRUE); colnames(aw)[6] <- "final_score_group"
aw$final_score_group <- factor(ifelse(is.na(aw$final_score_group), "non\nSCR", aw$final_score_group), levels = TIER_LEVELS)
lc <- read.delim(file.path(FIG, "CDS_local_coordinates.gtf"), header = FALSE, stringsAsFactors = FALSE) %>% group_by(V1) %>% mutate(start_cds = min(V4), stop_cds = max(V5))
lc <- as.data.frame(lc[!duplicated(lc$V1), c(1, 10, 11)]); colnames(lc)[1] <- "transcript_id"
exn <- read.table(file.path(FIG, "Dm6_all_genes_transcript_liftover.gtf"), quote = "\"", comment.char = "", stringsAsFactors = FALSE)
exn$length <- as.numeric(exn$V5) - as.numeric(exn$V4)
tl <- aggregate(exn$length, by = list(V12 = exn$V12), FUN = sum); colnames(tl) <- c("transcript_id", "aggregated_length"); tl$transcript_id <- gsub(";", "", tl$transcript_id)
aw <- merge(merge(aw, tl, "transcript_id", all.x = TRUE), lc, "transcript_id", all.x = TRUE)
aw <- aw[aw$start_str > 0, ]; aw <- aw[aw$start_cds > 0, ]; aw <- aw[aw$start_str < aw$aggregated_length, ]
aw <- aw[!is.na(aw$gene_ID), ]
ids <- read.table(file.path(FIG, "all_gene_ids_used_in_rnaz_search.tsv"), quote = "\"", comment.char = ""); colnames(ids) <- "gene_ID"
ids <- merge(ids, tiers[, c("gene_ID", "tier_group")], "gene_ID", all = TRUE); colnames(ids)[2] <- "final_score_group"
ids$final_score_group <- ifelse(is.na(ids$final_score_group), "non\nSCR", ids$final_score_group)
tot <- dplyr::count(ids[!duplicated(ids$gene_ID), ], final_score_group)
pos <- aw[aw$RNAZ_score > 0.8, ]; pos <- dplyr::count(pos[!duplicated(pos$gene_ID), ], final_score_group)
dK <- merge(tot, pos, "final_score_group"); colnames(dK) <- c("final_score_group", "genes_submitted_to_rnaz", "genes_with_secondary_structures")
dK$prop <- dK$genes_with_secondary_structures / dK$genes_submitted_to_rnaz * 100
dK$final_score_group <- factor(dK$final_score_group, levels = TIER_LEVELS)
# Fisher tests (tier vs non-SCR, BH) - the original code computed them but typed the stars in by hand; here they come from the tests
nn <- dK[dK$final_score_group == "non\nSCR", ]
fk <- do.call(rbind, lapply(c("tier1", "tier2", "tier3", "tier4"), function(t) { d <- dK[dK$final_score_group == t, ]
  ft <- fisher.test(matrix(c(d$genes_with_secondary_structures, d$genes_submitted_to_rnaz - d$genes_with_secondary_structures,
                             nn$genes_with_secondary_structures, nn$genes_submitted_to_rnaz - nn$genes_with_secondary_structures), nrow = 2, byrow = TRUE))
  data.frame(group = t, p_value = ft$p.value, odds_ratio = unname(ft$estimate)) }))
fk$FDR <- p.adjust(fk$p_value, "BH")
fk$stars <- cut(fk$FDR, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf), labels = c("****", "***", "**", "*", "NS"))
# bracket heights: the original hand-placed positions (80/62/51/47) = max(bar, non-SCR bar) + 4.8/2.9/2.1/9.1, kept nested >= 3 apart
pn <- nn$prop; pk <- sapply(c("tier1", "tier2", "tier3", "tier4"), function(t) dK$prop[dK$final_score_group == t])
yk <- pmax(pk, pn) + c(4.8, 2.9, 2.1, 9.1); for (i in 3:1) yk[i] <- max(yk[i], yk[i + 1] + 4.5)   # >= 4.5 apart so stars clear the bracket above
fk$y_position <- yk
w(dK, "fig2K_data.tsv"); w(fk, "fig2K_fisher.tsv")
panels$K <- ggplot(dK, aes(x = final_score_group, y = prop, fill = final_score_group, label = genes_with_secondary_structures)) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.8) + scale_fill_manual(values = TIER_COLS)
for (i in 1:4) panels$K <- panels$K + geom_signif(comparisons = list(c("non\nSCR", fk$group[i])), annotation = as.character(fk$stars[i]),
                                                  y_position = fk$y_position[i], size = 0.5, textsize = 5)
panels$K <- panels$K + geom_text(position = position_dodge(width = 0.9), vjust = 0, hjust = 0.5, size = 4) +
  labs(y = "% of genes with \n conserved RNA structures", x = NULL) + theme_classic(base_size = 20) + theme(legend.position = "none")

# L: % of structured nucleotides around the stop (+-150 nt), overlapping RNAz windows (score > 0.8) merged per gene
# NOTE (OQ55): the original filtered with `all_windows[table_for_stretching_plot$start_cds > 0, ]` (a column of a different
# table, recycled); the intended filter `start_cds > 0` on the windows themselves is used here (already applied above).
gid_tid <- data.frame(transcript_id = gsub(";", "", exn$V12), gene_ID = gsub(";", "", exn$V10))
ids2 <- merge(merge(ids, gid_tid, "gene_ID", all.x = TRUE), lc, "transcript_id", all.x = TRUE) %>% distinct()
mg <- aw[aw$RNAZ_score > 0.8 & !is.na(aw$RNAZ_score), ] %>% group_by(gene_ID) %>% mutate(interval = ivs::iv(start_str, stop_str)) %>%
  mutate(overlap_group_id = ivs::iv_identify_group(interval)) %>% ungroup() %>% group_by(gene_ID, overlap_group_id) %>%
  summarise(start = min(start_str), stop = max(stop_str), original_structures_count = n(), .groups = "drop")
mg <- merge(mg, aw[, c("gene_ID", "final_score_group", "start_cds", "stop_cds")], "gene_ID") %>% distinct()
THR <- 150
snt <- mg %>% mutate(nt_length = stop - start + 1) %>% group_by(gene_ID, start, stop, stop_cds, final_score_group) %>% mutate(tmp = nt_length) %>%
  uncount(weights = tmp, .remove = FALSE) %>% mutate(nt_position = start + (row_number() - 1)) %>% ungroup() %>%
  mutate(rel_pos = nt_position - stop_cds) %>% filter(rel_pos >= -THR, rel_pos <= THR)
tr <- ids2 %>% distinct(gene_ID, final_score_group, start_cds, stop_cds) %>% mutate(min_window = stop_cds - THR, max_window = stop_cds + THR)
ref <- expand.grid(rel_pos = -THR:THR, final_score_group = unique(as.character(mg$final_score_group)), stringsAsFactors = FALSE)
ref$n_transcripts <- mapply(function(rp, g) sum(tr$final_score_group == g & tr$min_window <= rp + tr$stop_cds & tr$max_window >= rp + tr$stop_cds, na.rm = TRUE),
                            ref$rel_pos, ref$final_score_group)
num <- dplyr::count(snt %>% mutate(final_score_group = as.character(final_score_group)), final_score_group, rel_pos, name = "n_struct_nt")
dL <- ref %>% left_join(num, by = c("final_score_group", "rel_pos")) %>%
  mutate(n_struct_nt = replace_na(n_struct_nt, 0), perc_struct = 100 * n_struct_nt / n_transcripts,
         rel_pos_new = ifelse(rel_pos <= -3, rel_pos + 2, rel_pos + 3), final_score_group = factor(final_score_group, levels = TIER_LEVELS))
w(dL, "fig2L_data.tsv")
panels$L <- ggplot(dL, aes(x = rel_pos_new, y = perc_struct, color = final_score_group)) + geom_line(linewidth = 1) +
  scale_color_manual(values = TIER_COLS) + geom_vline(xintercept = 1:3, linetype = 2, color = "darkred") +
  labs(x = "Position relative to stop codon", y = "% of structured nt", color = "Tier") + theme_classic(base_size = 20) +
  theme(axis.title.x = element_blank(), axis.text = element_text(colour = "black"), legend.position = "none") +
  scale_x_continuous(breaks = setdiff(seq(-THR, THR, 25), 0))

# ================= D: sequence logos (Rmd l.5051-5210, "logo_last30nt" / "logo_first30nt") =================
# last 15 nt before the 1st stop (window -18..-3 of the CDS incl. stop) and first 15 nt of the SCR extension (+4..+18)
suppressPackageStartupMessages(library(ggseqlogo))
tl_cat <- function(tid) ifelse(tid %in% names(tid_tier), tid_tier[tid], ifelse(tid %in% ultra_tids, "Ultra\nstop", "non\nSCR"))
seqt$category <- tl_cat(seqt$transcript_id)
LOGO_GROUPS <- c("tier1", "tier2", "tier3", "tier4", "Ultra\nstop", "non\nSCR")
win_before <- function(x) { n <- nchar(x); st <- n - 18 + 1; en <- n - 3; ifelse(st >= 1 & en >= st, substr(x, st, en), NA) }
win_after <- function(x) ifelse(nchar(x) >= 15, substr(x, 1, 15), NA)
logo_set <- function(region, fun, breaks, labels) {
  d <- seqt[seqt$region == region, ]; d$win <- fun(d$rna_seq); d <- d[!is.na(d$win) & nchar(d$win) == 15, ]
  lst <- lapply(LOGO_GROUPS, function(g) d$win[d$category == g]); names(lst) <- LOGO_GROUPS
  lst <- lst[sapply(lst, length) > 1]
  list(seqs = lst, plots = lapply(names(lst), function(g) ggseqlogo(lst[[g]], method = "bits", seq_type = "dna") + theme_classic(base_size = 16) +
    scale_x_continuous(breaks = breaks, labels = labels) +
    theme(axis.title.x = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none",
          axis.text.x = element_text(color = "black"))) |> setNames(names(lst)))
}
LB <- logo_set("main_orf", win_before, c(15, 14, 13, 10, 7, 4, 1), c(-1, -2, -3, -6, -9, -12, -15))
LA <- logo_set("second_orf", win_after, c(1, 2, 3, 6, 9, 12, 15), c(4, 5, 6, 9, 12, 15, 18))
w(data.frame(group = rep(names(LB$seqs), sapply(LB$seqs, length)), window = "before_stop", seq = unlist(LB$seqs)), "fig2D_before_stop_seqs.tsv")
w(data.frame(group = rep(names(LA$seqs), sapply(LA$seqs, length)), window = "after_stop", seq = unlist(LA$seqs)), "fig2D_after_stop_seqs.tsv")
panels$D_before <- LB$plots; panels$D_after <- LA$plots

# ================= B: stop codon context (Rmd l.1435-2039, "nt_context_3_test") =================
# % of genes with each nucleotide at -3..-1 (CDS) and +4..+6 (extension), per tier and stop codon; borders = consensus
# bias for all 3 stops (binomial vs 25 %, FDR < 0.05 for each stop; Fisher-combined); boxes = top 5 regression trends
# across tiers (binomial GLM, FDR < 1e-3; broom::tidy replaced by coef(summary()) - same numbers).
tn <- table_nt %>% rowwise() %>% mutate(L = str_length(rna_seq),
  `nt_rel_-1` = if_else(region == "main_orf", substr(rna_seq, L - 3, L - 3), NA_character_),
  `nt_rel_-2` = if_else(region == "main_orf", substr(rna_seq, L - 4, L - 4), NA_character_),
  `nt_rel_-3` = if_else(region == "main_orf", substr(rna_seq, L - 5, L - 5), NA_character_),
  nt_rel_1 = if_else(region == "second_orf", substr(rna_seq, 1, 1), NA_character_),
  nt_rel_2 = if_else(region == "second_orf", substr(rna_seq, 2, 2), NA_character_),
  nt_rel_3 = if_else(region == "second_orf", substr(rna_seq, 3, 3), NA_character_),
  stop_codon = if_else(region == "main_orf", substr(rna_seq, L - 2, L), NA_character_)) %>% ungroup()
relc <- c(paste0("nt_rel_-", 3:1), paste0("nt_rel_", 1:3))
tw <- tn %>% pivot_wider(id_cols = gene_ID, names_from = region, values_from = c(stop_codon, all_of(relc)), names_glue = "{.value}_{region}")
tw <- tw[, colSums(!is.na(tw)) > 0]
tw <- merge(tw, tiers[, c("tier_group", "gene_ID")], "gene_ID", all.x = TRUE) %>% mutate(tier_group = ifelse(is.na(tier_group), "non\nSCR", tier_group))
pretty_rel <- c(setNames(paste0(-10:-1), paste0("nt_rel_-", 10:1)), setNames(paste0(4:14), paste0("nt_rel_", 1:10)))
plot_long_char <- tw %>% dplyr::select(gene_ID, tier_group, stop_codon_main_orf, all_of(paste0("nt_rel_-", 3:1, "_main_orf")), all_of(paste0("nt_rel_", 1:3, "_second_orf"))) %>%
  pivot_longer(cols = -c(gene_ID, tier_group, stop_codon_main_orf), names_to = "metric", values_to = "value") %>%
  mutate(tier_group = factor(tier_group, levels = TIER_LEVELS), metric = factor(pretty_rel[sub("_(main_orf|second_orf)$", "", metric)], levels = c("-3", "-2", "-1", "4", "5", "6", "7")))
cnt <- plot_long_char %>% group_by(tier_group, stop_codon_main_orf, metric, value) %>% summarise(n = n(), .groups = "drop")
pct <- cnt %>% group_by(tier_group, metric, stop_codon_main_orf) %>% mutate(perc = 100 * n / sum(n)) %>% ungroup()
glm_tr <- cnt %>% mutate(tier_num = as.numeric(factor(tier_group, levels = TIER_LEVELS))) %>% group_by(tier_group, stop_codon_main_orf, metric) %>%
  mutate(total = sum(n, na.rm = TRUE)) %>% ungroup() %>% group_by(stop_codon_main_orf, metric, value) %>%
  group_modify(function(dat, key) {
    if (dplyr::n_distinct(dat$tier_num[!is.na(dat$n) & dat$total > 0]) < 2) return(tibble(estimate = NA_real_, p.value = NA_real_))
    cf <- coef(summary(suppressWarnings(glm(cbind(n, total - n) ~ tier_num, data = dat, family = binomial()))))
    tibble(estimate = cf["tier_num", 1], p.value = cf["tier_num", 4]) }) %>% ungroup() %>%
  mutate(FDR = p.adjust(p.value, "BH"))
nt_stop <- cnt[cnt$metric != "7", ] %>% mutate(metric = droplevels(metric), value = factor(value, levels = c("A", "C", "G", "T")),
  stop_codon_main_orf = factor(stop_codon_main_orf, levels = c("TAA", "TAG", "TGA"))) %>% filter(!is.na(value), !is.na(stop_codon_main_orf)) %>%
  group_by(tier_group, metric, stop_codon_main_orf, value) %>% summarise(n = sum(n), .groups = "drop") %>%
  complete(tier_group, metric, stop_codon_main_orf, value, fill = list(n = 0)) %>% group_by(tier_group, metric, stop_codon_main_orf) %>%
  mutate(total = sum(n)) %>% ungroup() %>% mutate(perc = 100 * n / total, delta_perc = perc - 25,
  p_stop = mapply(function(a, b) binom.test(a, b, p = 0.25)$p.value, n, total)) %>%
  group_by(tier_group, metric, stop_codon_main_orf) %>% mutate(FDR_stop = p.adjust(p_stop, "BH")) %>% ungroup()
cons_nt <- nt_stop %>% group_by(tier_group, metric, value) %>% summarise(n_stops = n_distinct(stop_codon_main_orf),
  consistent_direction = ifelse(all(delta_perc > 0), "enriched", ifelse(all(delta_perc < 0), "depleted", "mixed")),
  p_combined = { ps <- p_stop; ps[ps == 0] <- .Machine$double.xmin; pchisq(-2 * sum(log(ps)), df = 2 * length(ps), lower.tail = FALSE) },
  all_sig_each_stop = all(FDR_stop < 0.05), .groups = "drop") %>% mutate(FDR_combined = p.adjust(p_combined, "BH"))
sig_cons <- cons_nt %>% filter(n_stops == 3, consistent_direction %in% c("enriched", "depleted"), all_sig_each_stop) %>%
  mutate(sig_consensus = TRUE) %>% dplyr::select(tier_group, metric, value, consistent_direction, sig_consensus)
sig_cons <- tidyr::expand_grid(sig_cons, stop_codon_main_orf = unique(pct$stop_codon_main_orf))
sig_trend <- glm_tr %>% filter(FDR < 1e-3) %>% arrange(desc(abs(estimate))) %>% slice_head(n = 5) %>% mutate(sig_trend = TRUE) %>%
  dplyr::select(stop_codon_main_orf, metric, value, sig_trend)
dB <- pct %>% mutate(metric = as.character(metric), value = as.character(value), tier_group = as.character(tier_group)) %>%
  left_join(sig_cons %>% mutate(metric = as.character(metric), value = as.character(value), tier_group = as.character(tier_group)),
            by = c("tier_group", "metric", "value", "stop_codon_main_orf")) %>%
  left_join(sig_trend %>% mutate(metric = as.character(metric), value = as.character(value)), by = c("stop_codon_main_orf", "metric", "value")) %>%
  filter(metric %in% c("-3", "-2", "-1", "4", "5", "6"), value %in% c("A", "C", "G", "T"), stop_codon_main_orf %in% c("TAA", "TAG", "TGA")) %>%
  mutate(tier_group = factor(tier_group, levels = TIER_LEVELS), value = factor(value, levels = c("A", "G", "C", "T")),
         metric = factor(metric, levels = c("-3", "-2", "-1", "4", "5", "6")),
         sig_consensus = !is.na(sig_consensus) & sig_consensus, sig_trend = !is.na(sig_trend) & sig_trend,
         fill_col = scales::col_numeric(c("#4575b4", "#D9E9FA", "white", "#fee0d2", "#d73027"), domain = c(0, 50))(pmin(perc, 50)),
         border_col = colorspace::darken(fill_col, amount = 0.5))
w(dB, "fig2B_data.tsv"); w(glm_tr, "fig2B_trend_glm.tsv"); w(cons_nt, "fig2B_consensus_bias.tsv")
panels$B <- ggplot(dB, aes(x = tier_group, y = value)) + geom_tile(aes(fill = perc), width = 0.73, height = 0.73) +
  geom_tile(data = subset(dB, sig_consensus), aes(color = border_col), fill = NA, width = 0.9, height = 0.9, linewidth = 0.35) + scale_color_identity() +
  geom_tile(data = subset(dB, sig_trend), fill = NA, color = "black", width = 1, height = 1, linewidth = 0.5) +
  scale_fill_gradientn(colours = c("#4575b4", "#D9E9FA", "white", "#fee0d2", "#d73027"), values = scales::rescale(c(0, 15, 25, 35, 50)), limits = c(0, 50),
                       oob = scales::squish, name = "% genes") +   # > 50 % shown in the top colour (default would paint them grey; none in the published data)
  facet_grid(stop_codon_main_orf ~ metric, switch = "y") + labs(x = "", y = "") + theme_classic(base_size = 12) +
  theme(strip.placement = "outside", axis.text.x = element_blank(), legend.position = "top")

# ================= C / G: amino acid composition vs nucleotide-shuffled expectation (Rmd l.2104-2887, 2890-3068) =================
# Order of operations kept exactly (set.seed(1) before 20 shuffles of the per-tier/region concatenated sequences, in
# group_by order) so that the shuffles are reproduced. broom::tidy replaced by coef(summary(lm)) (same numbers).
suppressPackageStartupMessages({ library(Biostrings); library(purrr) })
tc <- merge(table_nt, plot_long_char[!duplicated(plot_long_char$gene_ID), c("gene_ID", "stop_codon_main_orf")], "gene_ID") %>%
  mutate(protein_seq = sub("\\*$", "", protein_seq)) %>% as_tibble()
tc$tier_group <- as.character(tc$tier_group)
tc$aa_list <- strsplit(tc$protein_seq, split = "")
aa_long <- tc %>% tidyr::unnest(cols = aa_list) %>% dplyr::rename(aa = aa_list)
aa_percent <- aa_long %>% group_by(region, tier_group, aa) %>% summarise(n = n(), .groups = "drop") %>% group_by(region, tier_group) %>%
  mutate(perc = 100 * n / sum(n)) %>% ungroup() %>% filter(aa != "X") %>%
  mutate(region_mod = ifelse(region == "main_orf", "Canonical ORF", "SCR extension"))
aa_counts <- aa_long %>% group_by(tier_group, region, aa) %>% summarise(n = n(), .groups = "drop") %>%
  left_join(aa_long %>% group_by(tier_group, region) %>% summarise(total = n(), .groups = "drop"), by = c("tier_group", "region"))
fisher_results <- aa_counts %>% pivot_wider(names_from = region, values_from = c(n, total), values_fill = 0) %>% rowwise() %>%
  mutate(fisher_p = fisher.test(matrix(c(n_main_orf, total_main_orf - n_main_orf, n_second_orf, total_second_orf - n_second_orf), nrow = 2))$p.value) %>%
  ungroup() %>% mutate(FDR = p.adjust(fisher_p, "BH"), stars = ifelse(FDR < 0.01, "*", ""))
AAs <- c("A", "V", "L", "I", "M", "F", "W", "P", "G", "S", "T", "C", "Y", "N", "Q", "K", "R", "H", "D", "E")
N_SHUFFLES <- 20; set.seed(1)
shuffle_nt <- function(seq) paste(sample(strsplit(seq, "")[[1]]), collapse = "")
safe_translate <- function(nt) { L <- nchar(nt); nt <- substr(nt, 1, L - (L %% 3))
  gsub("\\*", "", suppressWarnings(as.character(translate(DNAString(nt), if.fuzzy.codon = "solve")))) }
fast_aa_count <- function(a) { out <- setNames(integer(length(AAs)), AAs); out[] <- as.integer(table(factor(strsplit(a, "", fixed = TRUE)[[1]], levels = AAs))); out }
nt_concat <- tc %>% group_by(tier_group, region) %>% summarise(nt_concat = paste0(rna_seq, collapse = ""), .groups = "drop")
shuf <- nt_concat %>% tidyr::expand_grid(shuffle_id = seq_len(N_SHUFFLES)) %>%
  mutate(nt_shuffled = map_chr(nt_concat, shuffle_nt), aa_shuffled = map_chr(nt_shuffled, safe_translate), aa_counts = purrr::map(aa_shuffled, fast_aa_count)) %>%
  dplyr::select(tier_group, region, shuffle_id, aa_counts)
shuf_mean <- shuf %>% unnest_wider(aa_counts) %>% pivot_longer(cols = all_of(AAs), names_to = "aa", values_to = "n") %>%
  group_by(shuffle_id, tier_group, region) %>% mutate(perc = 100 * n / sum(n)) %>% ungroup() %>%
  group_by(tier_group, region, aa) %>% summarise(mean_perc = mean(perc), sd_perc = sd(perc), .groups = "drop")
aa_both <- aa_percent %>% left_join(shuf_mean, by = c("tier_group", "region", "aa")) %>%
  mutate(z_shuffle = (perc - mean_perc) / sd_perc, p_shuffle = 2 * pnorm(-abs(z_shuffle))) %>% mutate(p_shuffle_FDR = p.adjust(p_shuffle, "BH"),
  star = ifelse(p_shuffle_FDR < 0.01, "*", ""))
# log2FC extension / canonical, its trend across tiers, and the amino-acid clustering used to order the rows
aa_wide <- aa_percent %>% mutate(rm = ifelse(region == "main_orf", "canonical", "extension")) %>% dplyr::select(tier_group, aa, rm, perc) %>%
  pivot_wider(names_from = rm, values_from = perc) %>% mutate(log2FC = log2((extension + 0.01) / (canonical + 0.01)), metric = "Log2FC") %>%
  left_join(fisher_results %>% dplyr::select(tier_group, aa, stars), by = c("tier_group", "aa")) %>%
  mutate(tier_group = factor(tier_group, levels = TIER_LEVELS), tier_num = as.numeric(tier_group))
trend_c <- aa_wide %>% group_by(aa) %>% group_modify(function(d, k) { cf <- coef(summary(lm(log2FC ~ tier_num, data = d)))
  tibble(estimate = cf["tier_num", 1], p.value = cf["tier_num", 4]) }) %>% ungroup() %>%
  mutate(FDR = p.adjust(p.value, "BH"), trend_symbol = ifelse(FDR < 0.1 & estimate > 0, "up", ifelse(FDR < 0.1 & estimate < 0, "down", "")))
aa_wide <- aa_wide %>% left_join(trend_c %>% dplyr::select(aa, trend_star = trend_symbol), by = "aa")
fitm <- aa_wide %>% group_by(aa) %>% group_modify(function(d, k) { f <- lm(log2FC ~ tier_num, data = d); tn <- sort(unique(d$tier_num))
  tibble(tier_num = tn, fitted = unname(predict(f, newdata = data.frame(tier_num = tn)))) }) %>% ungroup() %>%
  mutate(col_id = paste("Log2FC", tier_num, sep = "__")) %>% dplyr::select(aa, col_id, fitted) %>% pivot_wider(names_from = col_id, values_from = fitted) %>% as.data.frame()
rownames(fitm) <- fitm$aa; fitm$aa <- NULL
hc <- hclust(dist(fitm), method = "complete"); AA_ORDER <- rownames(fitm)[hc$order]
aa_both <- aa_both %>% mutate(aa = factor(aa, levels = AA_ORDER), tier_group = factor(tier_group, levels = rev(TIER_LEVELS)))   # rev: tier1 on top within a row (Rmd l.2462)
aa_wide <- aa_wide %>% mutate(aa = factor(aa, levels = AA_ORDER))
w(aa_both, "fig2C_composition_observed_vs_shuffled.tsv"); w(aa_wide, "fig2C_log2FC.tsv"); w(trend_c, "fig2C_log2FC_trend.tsv")
w(fisher_results, "fig2C_fisher_canonical_vs_extension.tsv"); w(data.frame(order = seq_along(AA_ORDER), aa = AA_ORDER), "fig2C_aa_order.tsv")
x_star_by_region <- aa_both %>% group_by(region_mod) %>% summarise(x_star = max(perc, mean_perc, na.rm = TRUE) + 1, .groups = "drop")
panels$C_comp <- ggplot(aa_both, aes(y = aa)) +
  geom_col(aes(x = mean_perc, fill = tier_group), position = position_dodge(width = 0.8), colour = "grey40", width = 0.7, alpha = 0.5) +
  geom_errorbarh(aes(xmin = mean_perc - sd_perc, xmax = mean_perc + sd_perc, color = tier_group), position = position_dodge(width = 0.8), height = 0.3) +
  geom_point(aes(x = perc, fill = tier_group), size = 2.4, position = position_dodge(width = 0.8), shape = 21, color = "black", stroke = 0.6) +
  facet_wrap(~region_mod, nrow = 1, scales = "free_x") + scale_color_manual(values = TIER_COLS) + scale_fill_manual(values = TIER_COLS) +
  labs(x = "% amino acid", y = "") + theme_classic(base_size = 20) + theme(legend.position = "none") +
  expand_limits(x = max(x_star_by_region$x_star) + 0.5)            # as originally (room for the star labels, Rmd l.2440)
panels$C_log2fc <- ggplot(aa_wide, aes(x = tier_group, y = aa, fill = log2FC)) +
  geom_tile(aes(color = stars != ""), linewidth = 0.3, width = 0.8, height = 0.8) +
  scale_color_manual(values = c("FALSE" = NA, "TRUE" = "black"), guide = "none") +
  scale_fill_gradientn(colours = c("#4575b4", "#D9E9FA", "white", "#fee0d2", "#d73027"), values = scales::rescale(c(-1, -0.25, 0, 0.25, 1)),
                       limits = c(-1.14, 1), oob = scales::squish, name = "Log2FC") + theme_classic(base_size = 20) + labs(x = "", y = "")

# ---- G: overall deviation from the shuffled expectation (Rmd l.2890-2946, p_dev1) ----
dG <- aa_both %>% mutate(z = perc - mean_perc) %>% group_by(region_mod, tier_group) %>%
  summarise(n_aa_used = sum(!is.na(z)), l2_znorm = sqrt(sum(z^2, na.rm = TRUE)), mean_abs_z = mean(abs(z), na.rm = TRUE), .groups = "drop") %>%
  mutate(tier_group = factor(tier_group, levels = TIER_LEVELS))
w(dG, "fig2G_data.tsv")
panels$G <- ggplot(dG, aes(x = tier_group, y = l2_znorm, fill = tier_group)) + geom_col() + facet_wrap(~region_mod, nrow = 1) +
  scale_fill_manual(values = TIER_COLS) + scale_x_discrete(expand = expansion(mult = c(0.02, 0.02))) +
  labs(y = expression(sqrt(sum((expected[freq] - observed[freq])^2)))) + theme_classic(base_size = 20) +
  theme(legend.position = "none", axis.title.x = element_blank(), panel.spacing.x = unit(0.4, "lines"))

saveRDS(panels, file.path(out, "fig2_panels.rds"))
message("Figure 2 panels written to ", out, ": ", paste(names(panels), collapse = ", "))
