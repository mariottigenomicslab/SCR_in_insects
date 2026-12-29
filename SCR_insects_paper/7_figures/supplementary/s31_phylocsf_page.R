#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S31 (manuscript layout): PhyloCSF, PhyloCSF-PsiEmp and score per codon of the SCR extension in
# the three frames, by group (conserved SCR, tiers 1-4, non-SCR), Wilcoxon vs non-SCR.
# Category: figure regeneration for any analysis version (faithful port; PhyloCSF values reused, not recomputed).
#
# Port of final_paper_figures.Rmd l.10100-10340 (caption media-1.pdf p.18).
#   input    data/inputs/suppl_figs/PhyloCSF3Frames.dmel5.57.dm3.tsv (copied 2026-12-03 from
#            readthrough_insects/R/Readthrough_project/, md5 in reports/suppl_figures_V05/input_checksums.md5);
#            filters FirstStopRelBranchLen >= 0.1, RegionRelBranchLen >= 0.1, no in-frame overlap with another CDS,
#            no downstream overlap, NumCodonsWithoutStops >= MIN_CODONS
#   MIN_CODONS env S31_MIN_CODONS, default 30 = the published figure (faithful reproduction). The notebook code and the
#            v1 Methods say 20, but only 30 reproduces the published S31: frame-0 medians (non SCR -455 vs ~-450
#            published; 20 gives -355) and all 45 readable stars (20 gives 7 mismatches, e.g. frame 0 tier 3 *** vs *).
#            User decision 2026-12-04: keep 30 (= published) and correct the Methods text. S31_MIN_CODONS=20 gives the
#            notebook's final-code variant.
#   groups   T3 rows with >= 1 model: conserved = Jungreis_predicted TRUE, otherwise tier (published 15-point score
#            12/8/4, or the T3 tier_group when the table carries score_max); transcripts not in T3 = non SCR.
#            One row per PhyloCSF interval (Frame x Strand x interval x transcript list), preferring a catalogue
#            transcript when the interval is shared (notebook df_nodup rule).
#   style    violin (trim FALSE) + box, 5-95 % trimmed per group, Wilcoxon vs non SCR (geom_signif, no tips),
#            facet by frame; notebook theme_classic(18), size 12 x 18 in. Print width 6.7 in -> min 21.5 pt on the
#            canvas at 12 in wide; canvas reduced to 9 x 13.5 in (min 10.7 pt): axis/strip text 13 pt, stars 4.6 mm (13 pt).
#   The notebook also merged the FlyBase CDS table (adds columns only; not needed here).
# Usage: [S31_MIN_CODONS=30] Rscript --vanilla workflow/figures/suppl/s31_phylocsf_page.R <run_dir> <out_dir> <tag>
# Outputs (never overwritten): S31_<tag>.pdf/.png, S31_<tag>_data.tsv, S31_<tag>_numbers.tsv
#   (runs before 2026-12-04 wrote untagged S31_data.tsv / S31_numbers.tsv)
# =============================================================================
WP <- Sys.getenv("SCR_WP", "1_input_data/source")   # input mirror (see config/paths.sh)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggsignif); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 3); run <- args[1]; out <- args[2]; tag <- args[3]
page <- file.path(out, paste0("S31_", tag, ".pdf"))
f_data <- file.path(out, paste0("S31_", tag, "_data.tsv")); f_nums <- file.path(out, paste0("S31_", tag, "_numbers.tsv"))
for (f in c(page, f_data, f_nums)) if (file.exists(f)) stop("exists, refusing to overwrite: ", f)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
nums <- list(); note <- function(panel, item, value) nums[[length(nums) + 1]] <<- data.frame(panel, item, value = as.character(value))

sc <- read.delim(file.path(run, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE)
if (!("score_max" %in% names(sc) || any(grepl("^ax_.*_score$", names(sc)))))
  sc$tier_group <- case_when(sc$final_score >= 12 ~ "tier1", sc$final_score >= 8 ~ "tier2", sc$final_score >= 4 ~ "tier3", TRUE ~ "tier4")
sc <- sc %>% filter(how_many_models_predicted != 0) %>%
  mutate(tier_group = ifelse(as.character(Jungreis_predicted) == "TRUE", "conserved", tier_group))
ph <- read.delim(file.path(WP, "data/inputs/suppl_figs/PhyloCSF3Frames.dmel5.57.dm3.tsv"))
min_codons <- as.integer(Sys.getenv("S31_MIN_CODONS", "30")); stopifnot(!is.na(min_codons))
note("all", "min NumCodonsWithoutStops", min_codons)
ph <- ph %>% filter(FirstStopRelBranchLen >= 0.1, RegionRelBranchLen >= 0.1, StopOverlapsOtherCDSinFrame == "",
                    DownstreamOverlap == "", NumCodonsWithoutStops >= min_codons)
note("all", "PhyloCSF intervals after filters", nrow(ph))
ph$transcripts_original <- ph$Transcripts
st <- ph %>% separate_rows(Transcripts, sep = ",") %>% mutate(transcript_id = trimws(Transcripts))
st <- merge(st, sc[, c("transcript_id", "gene_ID", "final_score", "tier_group")], "transcript_id", all.x = TRUE) %>%
  mutate(has_cat = !is.na(final_score))
d <- st %>% group_by(Frame, Strand, IntervalsWith2ndStop, transcripts_original) %>% filter(has_cat | !any(has_cat)) %>%
  dplyr::slice(1) %>% ungroup() %>%
  mutate(tier_group = factor(ifelse(is.na(tier_group), "non SCR", tier_group), levels = c("conserved", paste0("tier", 1:4), "non SCR")))
for (fr in sort(unique(d$Frame))) for (g in levels(d$tier_group)) note(paste0("frame ", fr), paste0("n ", g), sum(d$Frame == fr & d$tier_group == g))
write.table(d %>% select(Frame, Strand, IntervalsWith2ndStop, transcript_id, gene_ID, tier_group, PhyloCSF, PsiEmp, ScorePerCodon),
            f_data, sep = "\t", quote = FALSE, row.names = FALSE)

tier_cols <- c("#1D700F", "#5e3c99", "#b2abd2", "#fdb863", "#e66101", "grey")
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS.")))
make_violin <- function(y, ylab) {
  dt <- d %>% group_by(tier_group) %>%
    mutate(ql = quantile(.data[[y]], 0.05, na.rm = TRUE), qh = quantile(.data[[y]], 0.95, na.rm = TRUE)) %>%
    ungroup() %>% filter(.data[[y]] >= ql, .data[[y]] <= qh)      # notebook: per group over all frames
  lv <- levels(dt$tier_group); comps <- lapply(lv[lv != "non SCR"], function(x) c("non SCR", x))
  for (fr in sort(unique(dt$Frame))) for (cp in comps) {
    a <- dt[[y]][dt$Frame == fr & dt$tier_group == cp[1]]; b <- dt[[y]][dt$Frame == fr & dt$tier_group == cp[2]]
    if (length(a) && length(b)) { p <- wilcox.test(a, b)$p.value; note(paste0(y, " frame ", fr), paste("non SCR vs", cp[2]), sprintf("%s (p=%.3g)", stars(p), p)) }
  }
  rng <- range(dt[[y]], na.rm = TRUE); r <- diff(rng); if (!is.finite(r) || r == 0) r <- 1
  ggplot(dt, aes(x = tier_group, y = .data[[y]], fill = tier_group, color = tier_group)) +
    geom_violin(trim = FALSE, alpha = 0.6, width = 0.9) +
    geom_boxplot(fill = NA, width = 0.5, outlier.shape = NA, linewidth = 0.8, color = "black") +
    scale_fill_manual(values = tier_cols, guide = "none") + scale_color_manual(values = tier_cols, guide = "none") +
    geom_signif(comparisons = comps, test = wilcox.test, map_signif_level = TRUE,
                y_position = seq(rng[2] + 0.08 * r, rng[2] + 0.75 * r, length.out = length(comps)),   # notebook 0.45: labels collide at >= 8 pt
                tip_length = 0, colour = "black", textsize = 4.6) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) + facet_wrap(~Frame) + labs(x = NULL, y = ylab) +
    theme_classic(base_size = 14) +
    theme(axis.text = element_text(color = "black", size = 13), axis.text.x = element_text(angle = 25, hjust = 1),
          strip.text = element_text(size = 13), legend.position = "none")
}
fig <- make_violin("PhyloCSF", "PhyloCSF score") / make_violin("PsiEmp", "PsiEmp") / make_violin("ScorePerCodon", "ScorePerCodon")
ggsave(page, fig, width = 9, height = 13.5)
ggsave(sub("\\.pdf$", ".png", page), fig, width = 9, height = 13.5, dpi = 150)
write.table(bind_rows(nums), f_nums, sep = "\t", quote = FALSE, row.names = FALSE)
message("S31 written to ", out)
