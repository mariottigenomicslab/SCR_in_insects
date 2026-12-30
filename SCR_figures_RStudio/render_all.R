# Run every notebook in order, each in its own R session, and list which ones agree with the paper.
# From the folder SCR_figures_RStudio/:   Rscript render_all.R [notebooks at the same time, default 1] [notebook names ...]
# Writes output/<Figure>/ (tables, panels, CHECKS_*.tsv), output/reports/*.html and output/RENDER_SUMMARY.tsv.
# Ends with an error (exit code 1) if a notebook fails or a table differs from the paper.
if (!file.exists("R/helpers.R")) stop("Run this from the folder SCR_figures_RStudio/")
a <- commandArgs(TRUE); jobs <- if (length(a)) suppressWarnings(as.integer(a[1])) else 1L
if (is.na(jobs) || jobs < 1) stop("The first argument is the number of notebooks to run at the same time")
nb <- c("00_setup", sub("\\.Rmd$", "", list.files(pattern = "^Figure.*\\.Rmd$")))
if (length(a) > 1) { stopifnot(all(a[-1] %in% nb)); nb <- a[-1] }
if (!rmarkdown::pandoc_available()) stop("pandoc not found: run this inside RStudio (Terminal tab), or install pandoc")
dir.create("output/reports", recursive = TRUE, showWarnings = FALSE); dir.create("output/logs", showWarnings = FALSE)
one <- function(n) {
  t0 <- Sys.time(); log <- file.path("output/logs", paste0(n, ".log"))
  code <- sprintf("rmarkdown::render('%s.Rmd', output_dir = 'output/reports', intermediates_dir = tempfile('nb'), quiet = TRUE)", n)
  st <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = log, stderr = log)
  r <- data.frame(notebook = n, result = if (st == 0) "PASS" else "FAIL", seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat(sprintf("%-22s %s  %d s%s\n", n, r$result, r$seconds, if (st) paste0("  (see ", log, ")") else "")); r
}
res <- if (jobs == 1 || .Platform$OS.type == "windows") lapply(nb, one) else {
  # other notebooks read the results of these four, so they must be finished first
  first <- c("Figure1", "Figure3", "Figure5", "FigureS04")
  run <- function(x) parallel::mclapply(x, one, mc.cores = jobs, mc.preschedule = FALSE)
  c(lapply(nb[nb == "00_setup"], one), run(nb[nb %in% first]), run(nb[!nb %in% c("00_setup", first)])) }
res <- do.call(rbind, res)
write.table(res, "output/RENDER_SUMMARY.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat(sum(res$result == "PASS"), "of", nrow(res), "notebooks PASS\n"); if (any(res$result != "PASS")) quit(status = 1)
