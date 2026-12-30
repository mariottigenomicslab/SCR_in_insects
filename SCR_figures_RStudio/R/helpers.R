# =============================================================================
# helpers.R - small, NON-scientific helper functions shared by all figure notebooks.
#
# Nothing in this file changes a number. It only:
#   - builds file paths (input_file, expected_file),
#   - saves tables and plots (save_table, save_panel),
#   - compares what you computed with the paper's numbers (check_table, check_summary).
# All filtering, calculations, statistics and ggplot code are written out in the notebooks themselves.
# =============================================================================

# Where the processed input tables are (compressed .gz; R reads them directly, no need to unzip).
input_file <- function(name) {
  f <- file.path("data", "processed", paste0(name, ".gz"))
  if (!file.exists(f)) stop("Input file not found: ", f,
                            "\n  Are you running the notebook from the project folder? (open SCR_figures_RStudio.Rproj first)")
  f
}

# Where the expected V06 results of a figure are (the numbers behind the published panels).
expected_file <- function(figure, name) file.path("expected", figure, paste0(name, ".gz"))

# Make (once) the folder where this notebook writes its results, e.g. output/Figure2/.
# Nothing outside output/ is ever written.
make_output_dir <- function(figure) {
  d <- file.path("output", figure)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Save a table exactly the way the production pipeline does (tab-separated, no quotes, no row names;
# line breaks inside labels such as "non\nSCR" become a space so that every record stays on one line).
# Using the same format makes the comparison with the expected files byte-for-byte possible.
# raw = TRUE writes the labels unchanged, exactly as some production scripts do (Figure 1): a label such as
# "ultra\nstop" then splits its record over two lines. This is kept only so that the comparison stays byte-for-byte.
save_table <- function(x, name, out_dir = OUT, raw = FALSE) {
  x <- as.data.frame(x)
  if (!raw) for (cn in names(x)) if (is.character(x[[cn]]) || is.factor(x[[cn]])) x[[cn]] <- gsub("\n", " ", as.character(x[[cn]]))
  f <- file.path(out_dir, name)
  write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(f)
}

# Save one panel as a vector PDF (for zooming / printing) and a PNG (quick look).
# Uses the standard pdf() device, which exists on Windows, macOS and Linux without extra software.
save_panel <- function(p, name, width = 6, height = 5, out_dir = OUT) {
  pdf_file <- file.path(out_dir, paste0(name, ".pdf"))
  png_file <- file.path(out_dir, paste0(name, ".png"))
  suppressMessages(suppressWarnings({
    ggplot2::ggsave(pdf_file, p, width = width, height = height, device = grDevices::pdf, useDingbats = FALSE)
    ggplot2::ggsave(png_file, p, width = width, height = height, dpi = 120)
  }))
  invisible(c(pdf_file, png_file))
}

# ---------------------------------------------------------------------------------------------------------------
# Comparison with the paper's numbers.
# For a table you saved with save_table(), check_table() compares it with the expected V06 table and answers:
#   "identical"         the two files are byte-for-byte the same (the strongest possible agreement);
#   "equal (tolerance)" same rows, same columns, same text, numbers equal within a relative difference of 1e-6
#                       (tiny last-digit differences can appear between computers or R versions; they are harmless);
#   "DIFFERENT"         something really differs: the first differences are printed so you can investigate.
# column_tolerance = c(column = 5e-5): a wider relative tolerance for columns that come from an iterative model fit.
# not_compared = c("column", ...): columns that are shown but not compared; the message names them.
# Every result is also stored, so check_summary() at the end of the notebook can list them all.
# ---------------------------------------------------------------------------------------------------------------
.check_log <- new.env()
.check_log$rows <- list()

# Read a saved table; a record that a line break inside a label has split over several lines is joined again.
read_saved_table <- function(lines) {
  tabs <- nchar(gsub("[^\t]", "", lines)); joined <- character(length(lines)); n <- 0; i <- 1
  while (i <= length(lines)) {
    record <- lines[i]; found <- tabs[i]
    while (found < tabs[1] && i < length(lines)) { i <- i + 1; record <- paste(record, lines[i]); found <- found + tabs[i] }
    n <- n + 1; joined[n] <- record; i <- i + 1
  }
  read.delim(text = joined[seq_len(n)], check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}

check_table <- function(name, figure = FIGURE, out_dir = OUT, tolerance = 1e-6, column_tolerance = NULL, not_compared = NULL) {
  mine_file <- file.path(out_dir, name)
  exp_file  <- expected_file(figure, name)
  if (!file.exists(exp_file)) stop("No expected file for ", name)
  mine_lines <- readLines(mine_file, warn = FALSE)
  exp_lines  <- readLines(gzfile(exp_file), warn = FALSE)
  if (identical(mine_lines, exp_lines)) {
    status <- "identical"; detail <- paste(length(mine_lines) - 1, "rows")
  } else {
    a <- read_saved_table(mine_lines); b <- read_saved_table(exp_lines)
    stopifnot(all(c(names(column_tolerance), not_compared) %in% names(b)))
    if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) {
      status <- "DIFFERENT"
      detail <- sprintf("size or columns differ: yours %d x %d, expected %d x %d", nrow(a), ncol(a), nrow(b), ncol(b))
    } else {
      bad <- character(0)
      for (cn in setdiff(names(a), not_compared)) {
        x <- a[[cn]]; y <- b[[cn]]
        if (is.numeric(x) && is.numeric(y)) {
          same <- (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & (x == y | (is.finite(x) & is.finite(y) & abs(x - y) <= tolerance * pmax(1, abs(y)))))   # Inf equals only Inf
          if (cn %in% names(column_tolerance)) same <- same | (is.finite(x) & is.finite(y) & abs(x - y) <= column_tolerance[[cn]] * abs(y))
        } else same <- (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & as.character(x) == as.character(y))
        same[is.na(same)] <- FALSE
        if (!all(same)) bad <- c(bad, sprintf("column '%s': %d of %d values differ (first at row %d: yours %s, expected %s)",
                                               cn, sum(!same), length(same), which(!same)[1], x[which(!same)[1]], y[which(!same)[1]]))
      }
      if (length(bad)) { status <- "DIFFERENT"; detail <- paste(bad, collapse = "; ") }
      else { status <- "equal (tolerance)"; detail <- sprintf("%d rows; numbers agree within %g", nrow(a), tolerance)
        if (length(column_tolerance)) detail <- paste0(detail, " (", paste(sprintf("%s: %g", names(column_tolerance), column_tolerance), collapse = ", "), ")")
        if (length(not_compared)) detail <- paste0(detail, "; not compared: ", paste(not_compared, collapse = ", ")) }
    }
  }
  .check_log$rows[[name]] <- data.frame(table = name, result = status, detail = detail)
  mark <- if (status == "DIFFERENT") "✘" else "✔"
  cat(mark, name, ":", status, "-", detail, "\n")
  invisible(status)
}

check_summary <- function() {
  if (!length(.check_log$rows)) return(cat("No checks were run yet.\n"))
  s <- do.call(rbind, .check_log$rows); rownames(s) <- NULL
  s
}

# Last line of every figure notebook: stops with an error if any table differs from the paper, or if nothing was compared,
# so that a difference cannot go unnoticed (also when the notebook is run by render_all.R). To get the HTML report of a
# notebook that differs, run Sys.setenv(SCR_KEEP_REPORT = "1") first: the difference is then a warning.
stop_if_different <- function() {
  rows <- .check_log$rows
  if (!length(rows)) stop("No table was compared with the paper's numbers.")
  bad <- names(rows)[vapply(rows, function(r) r$result == "DIFFERENT", TRUE)]
  if (!length(bad)) return(cat("\u2714 All", length(rows), "compared tables agree with the paper.\n"))
  msg <- paste0(length(bad), " of ", length(rows), " tables DIFFER from the paper: ", paste(bad, collapse = ", "))
  if (nzchar(Sys.getenv("SCR_KEEP_REPORT"))) warning(msg, call. = FALSE) else stop(msg, call. = FALSE)
}
