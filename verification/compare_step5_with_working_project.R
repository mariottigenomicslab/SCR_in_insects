#!/usr/bin/env Rscript
# =============================================================================
# Release step 5 (wet-lab experiments: reporter screen + dual-luciferase, Figure 3 D-K): verification against the
# working project. Read-only except the one output TSV. Run from the project root (SCR_reproducibility/):
#   Rscript --vanilla release/verification/compare_step5_with_working_project.R <out.tsv>
# Checks (byte identity, md5; PNG pages are deterministic, PDFs are skipped because they embed a creation date)
#   A. data + stats: release results/5_experiments/{data,stats} vs working project results/fig3_screen_luciferase/
#      {data,stats} (written by workflow/fig3_screen_luciferase/run_fig3.sh). Expected exceptions: extract_log.txt
#      (records the relative path of the Excel file; same md5 of the source) and the 3 files of the experimental refit
#      (10_screen_nbglm_refit.R, category 3, not part of the release).
#   B. GUARD (V05): release 6_figure3_panels.R with the V05 catalogue
#      (_earlier_test_runs/step5_V05_guard) vs the working-project V05 render r7.
#   C. V06: release 6_figure3_panels.R with label V06_unique_without_Chen (_earlier_test_runs/step5_V06_longlabel)
#      vs the working project's UNCHANGED 30_fig3_panels.R on V06 (figures/V06_unique_without_Chen/r1). The release run
#      itself uses the short label "V06", which only changes the caption text of panel I and the file name.
#   D. Supplementary Figures S22, S23, S25-S31, S33, S37 (+ S39 sequences): numbers in results/5_experiments/
#      supplementary/ vs working project results/suppl_wetlab/{luciferase,screen,proteomics,rnafold}; pages vs the
#      working-project renders: r5 for the luciferase figures (S25, S26, S29-S31, S37; rendered after their labels and
#      jitter were seeded on 2026-12-04), r4 for the screen figures and S33. S39: the release page equals a fresh conversion of the authors' drawing
#      (docs/manuscript/figures_original/structures.ai; user decision 2026-12-04: not redrawn).
#   E. Determinism: two complete fresh runs of run_experiments.sh (_earlier_test_runs/step5_full_run2, _run3) give
#      identical outputs, and the stored release results equal run 2 (every file except PDFs and sessionInfo).
#   F. Figure 3 as published (authors' page + tier digits; 6b_figure3_published_page.R, copy of
#      workflow/fig3_screen_luciferase/31_fig3_reference_layout.R): release pages (_earlier_test_runs/step5_fig3page,
#      V05 + V06 with the working project's labels) vs the working project's pages in results/figures/reference_layout
#      (session 0d; the V06 page is the corrected one, not ..._r2_published_layout.pdf); pages compared as PNG (150 dpi).
#      NOTE (Confirmed): the redrawn digits/footnote use the font R finds for Arial; with another HOME (fontconfig) it
#      falls back to LiberationSans, so pages are identical only on a machine with the same fonts. The tier digits used
#      (marks_used.tsv) are compared byte by byte.
# =============================================================================
out <- commandArgs(TRUE)[1]; stopifnot(!is.na(out), !file.exists(out))
REL <- "release/SCR_insects_paper/results"; R5 <- file.path(REL, "5_experiments"); W <- "results/fig3_screen_luciferase"
rows <- list(); add <- function(check, release, reference, status) rows[[length(rows) + 1]] <<- data.frame(check, release, reference, status)
md5 <- function(f) unname(tools::md5sum(f))
same <- function(check, a, b) add(check, a, b, if (!file.exists(a) || !file.exists(b)) "MISSING" else if (md5(a) == md5(b)) "IDENTICAL" else "DIFFERENT")
files <- function(d) sort(setdiff(list.files(d, recursive = TRUE), list.files(d, recursive = TRUE, pattern = "\\.pdf$|sessionInfo")))

for (d in c("data", "stats")) for (f in list.files(file.path(W, d))) {
  a <- file.path(R5, d, f); b <- file.path(W, d, f)
  if (f %in% c("screen_hits_published.tsv", "screen_refit_agreement.tsv", "screen_stats_per_structure.tsv"))
    add(paste("A", d, "(experimental refit, not released)"), a, b, if (file.exists(a)) "UNEXPECTED" else "NOT_IN_RELEASE (expected)")
  else if (f == "extract_log.txt") {
    la <- readLines(a); lb <- readLines(b)
    add("A data: extract log (path of source differs only)", a, b,
        if (identical(la[-1], lb[-1]) && sub(".*md5 ", "", la[1]) == sub(".*md5 ", "", lb[1])) "IDENTICAL except source path" else "DIFFERENT")
  } else same(paste("A", d), a, b)
}
G <- file.path(REL, "_earlier_test_runs/step5_V05_guard/figure3"); r7 <- file.path(W, "figures/V05_simplified_essential/r7")
for (f in files(r7)) same("B guard V05: Figure 3", file.path(G, f), file.path(r7, f))
L <- file.path(REL, "_earlier_test_runs/step5_V06_longlabel/figure3"); v6 <- file.path(W, "figures/V06_unique_without_Chen/r1")
for (f in grep("^Figure3_published_layout|^README_superseded", files(v6), value = TRUE, invert = TRUE)) same("C V06: Figure 3", file.path(L, f), file.path(v6, f))
same("C V06: panel I tier marks of the release run (label V06)", file.path(R5, "figure3/panel_I_tier_marks.tsv"), file.path(v6, "panel_I_tier_marks.tsv"))
S <- file.path(R5, "supplementary"); WS <- "results/suppl_wetlab"
for (d in c("luciferase", "screen", "proteomics", "rnafold")) for (f in list.files(file.path(WS, d), pattern = "\\.(tsv|fa|txt)$"))
  same(paste("D suppl. numbers:", d), file.path(S, d, f), file.path(WS, d, f))
for (f in c("S25", "S26", "S29", "S30", "S31", "S37")) same("D suppl. page (vs r5)", file.path(R5, "supplementary_figures", paste0(f, ".png")), file.path(WS, "figures/r5", paste0(f, ".png")))
for (f in c("S22", "S23", "S27", "S28", "S33")) same("D suppl. page (vs r4)", file.path(R5, "supplementary_figures", paste0(f, ".png")), file.path(WS, "figures/r4", paste0(f, ".png")))
tmp <- tempfile(); dir.create(tmp)
system2("pdftocairo", c("-pdf", "docs/manuscript/figures_original/structures.ai", file.path(tmp, "S39.pdf")))
system2("pdftoppm", c("-r", "150", "-png", "-singlefile", file.path(tmp, "S39.pdf"), file.path(tmp, "S39")))
same("D suppl. page S39 (authors' drawing)", file.path(R5, "supplementary_figures/S39.png"), file.path(tmp, "S39.png"))
E2 <- file.path(REL, "_earlier_test_runs/step5_full_run2/5_experiments"); E3 <- file.path(REL, "_earlier_test_runs/step5_full_run3/5_experiments")
for (f in files(E2)) { same("E determinism: run 2 vs run 3", file.path(E3, f), file.path(E2, f)); same("E stored release results vs run 2", file.path(R5, f), file.path(E2, f)) }
FP <- file.path(REL, "_earlier_test_runs/step5_fig3page"); RL <- "results/figures/reference_layout"
png_of <- function(pdf) { o <- tempfile(); system2("pdftoppm", c("-r", "150", "-png", "-singlefile", pdf, o)); paste0(o, ".png") }
same("F Figure 3 published page V05 (vs working project)", png_of(file.path(FP, "V05_2.pdf")), png_of(file.path(RL, "Figure3_V05_simplified_essential_published_layout.pdf")))
same("F Figure 3 published page V06 (vs working project, corrected)", png_of(file.path(FP, "V06_a.pdf")), png_of(file.path(RL, "Figure3_V06_unique_without_Chen_published_layout.pdf")))
same("F Figure 3 tier digits used V05", file.path(FP, "V05_2_marks_used.tsv"), file.path(RL, "Figure3_V05_simplified_essential_published_layout_marks_used.tsv"))
same("F Figure 3 tier digits used, release run (label V06) vs working project V06", file.path(R5, "figure3/Figure3_marks_used.tsv"), file.path(RL, "Figure3_V06_unique_without_Chen_published_layout_marks_used.tsv"))
same("F Figure 3 stored release page vs fresh full run 5", file.path(R5, "figure3/Figure3.png"), file.path(REL, "_earlier_test_runs/step5_full_run5/5_experiments/figure3/Figure3.png"))
res <- do.call(rbind, rows); write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(table(res$status))
