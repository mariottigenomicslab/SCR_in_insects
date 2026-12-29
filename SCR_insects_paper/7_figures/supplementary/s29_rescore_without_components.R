#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S29, part 1: composite score without the components that a Figure 2 panel displays.
#
# Re-tiers the V06 catalogue with composite scores that LEAVE OUT the components a Figure 2 panel displays, so the
# panel can be redrawn with tiers that do not use that quantity:
#   noLength        - without (iv) SCR extension length                         -> Figure 2E
#   noGC3CAI        - without (v-vi) G/C-ending codons and (vii-viii) CAI,        -> Figure 2F
#                     canonical CDS + extension (CAI tracks GC3 in Drosophila)
#   noConservation_sizeMatched - without (ix-x) stop codon conservation and      -> Figure 2I, 2J
#                     (xiii-xiv) nucleotide/protein conservation of the extension
#   control         - nothing removed (must reproduce the V06 tiers exactly; guard)
# Nothing is refitted: same catalogue (2,377 genes), same classifier calls and component thresholds; only the sum
# and the tier boundaries change. Missing components count as 0 (as in the published score).
# Tier boundaries: the V06 boundaries 12/9/6 of 15 points (80/60/40 % of the maximum) scaled to the new maximum and
# rounded to the nearest integer (fixed rule, chosen before looking at the panels; not tuned).
# Variants ending in "_sizeMatched" (conservation only) instead use the integer boundaries
# whose tier sizes are closest to the V06 tier sizes (minimum sum of absolute differences; rule on sizes only): the
# proportional rule (9/7/4) left only 135 genes in tier 4.
#
# Sensitivity analysis: the catalogue itself is unchanged.
# Usage: Rscript --vanilla s29_rescore_without_components.R <folder with c05_ml/ and c06_scoring/> <out dir>
#   writes <out>/<variant>/c06_scoring/scored_candidates_T3.tsv (+ c05_ml/extension_lengths.tsv copy) = a "run dir"
#   readable by 7_figures/main/fig2_panels.R; <out>/tier_sizes.tsv; <out>/tier_crosstab.tsv
# =============================================================================
args <- commandArgs(TRUE); stopifnot(length(args) == 2)
tab <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
sc <- read.delim(file.path(tab, "c06_scoring/scored_candidates_T3.tsv"), stringsAsFactors = FALSE, check.names = FALSE)

comp <- c("second_orf_length_score", "SC_main_conservation_score", "SC_second_conservation_score",
          "mean_spanning_stop_codon_score", "mean_spanning_stop_codon_in_frame_score", "GC3_main_score", "GC3_second_score",
          "CAI_main_score", "CAI_second_score", "seq_identity_nt.second_score", "seq_identity_prot.second_score", "fold_change_score")
stopifnot(all(comp %in% names(sc)), all(sc$score_max == 15), all(sc$tier_boundaries == "12/9/6"))
full <- sc$how_many_models_predicted + rowSums(sc[comp], na.rm = TRUE)
stopifnot(all(full == sc$final_score))                         # guard: score arithmetic reproduced

variants <- list(control = character(0), noLength = "second_orf_length_score",
                 noGC3CAI = c("GC3_main_score", "GC3_second_score", "CAI_main_score", "CAI_second_score"),
                 noConservation_sizeMatched = c("SC_main_conservation_score", "SC_second_conservation_score",
                                                "seq_identity_nt.second_score", "seq_identity_prot.second_score"))
tier_of <- function(s, b) ifelse(s >= b[1], "tier1", ifelse(s >= b[2], "tier2", ifelse(s >= b[3], "tier3", "tier4")))
sizes <- list(); xt <- list()
for (v in names(variants)) {
  drop <- variants[[v]]; mx <- 15 - length(drop)
  s <- full - if (length(drop)) rowSums(sc[drop], na.rm = TRUE) else 0
  b <- round(c(12, 9, 6) / 15 * mx)
  if (grepl("_sizeMatched$", v)) {
    ref <- as.integer(table(factor(sc$tier_group, levels = paste0("tier", 1:4))))
    g <- subset(expand.grid(a = 1:mx, b = 1:mx, c = 1:mx), a > b & b > c)
    g$d <- apply(g, 1, function(r) sum(abs(as.integer(table(factor(tier_of(s, r), levels = paste0("tier", 1:4)))) - ref)))
    b <- unlist(g[which.min(g$d), c("a", "b", "c")])
  }
  x <- sc; x$final_score <- s; x$tier_group <- tier_of(s, b); x$score_max <- mx
  x$tier_boundaries <- paste(b, collapse = "/"); x$components_removed <- if (length(drop)) paste(drop, collapse = ",") else "none"
  if (v == "control") stopifnot(identical(x$tier_group, sc$tier_group))   # guard: V06 tiers reproduced
  d <- file.path(out, v); dir.create(file.path(d, "c06_scoring"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(d, "c05_ml"), showWarnings = FALSE)
  write.table(x, file.path(d, "c06_scoring/scored_candidates_T3.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  file.copy(file.path(tab, "c05_ml/extension_lengths.tsv"), file.path(d, "c05_ml/extension_lengths.tsv"), overwrite = TRUE)
  tt <- table(factor(x$tier_group, levels = paste0("tier", 1:4)))
  sizes[[v]] <- data.frame(variant = v, components_removed = x$components_removed[1], score_max = mx,
                           boundaries = x$tier_boundaries[1], tier = names(tt), n = as.integer(tt),
                           conserved_SCR = as.integer(tapply(sc$Jungreis_predicted %in% c(TRUE, "TRUE", 1),
                                                             factor(x$tier_group, levels = paste0("tier", 1:4)), sum)))
  xt[[v]] <- as.data.frame(table(V06_tier = sc$tier_group, new_tier = x$tier_group)); xt[[v]] <- cbind(variant = v, xt[[v]])
}
write.table(do.call(rbind, sizes), file.path(out, "tier_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, xt), file.path(out, "tier_crosstab.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(do.call(rbind, sizes), row.names = FALSE)
