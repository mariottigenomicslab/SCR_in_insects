#!/usr/bin/env Rscript
# Export every ggplot object stored in a panels .rds (fig1_panels.rds, fig2_panels.rds, fig4_panels.rds, ...) as its own
# vector PDF (cairo, Arial). These are the plots whose ggplot_build() data the exact-layout scripts redraw on the reference
# page; they show the plotted data and statistics with the R default styling (the page styling lives in *_reference_layout.R).
# Usage: Rscript --vanilla workflow/figures/export_panels.R <panels.rds> <out dir> <prefix> [width_in=6] [height_in=5]
suppressPackageStartupMessages(library(ggplot2))
a <- commandArgs(TRUE); stopifnot(length(a) >= 3)
x <- readRDS(a[1]); out <- a[2]; pre <- a[3]
wd <- if (length(a) >= 4) as.numeric(a[4]) else 6; ht <- if (length(a) >= 5) as.numeric(a[5]) else 5
dir.create(out, recursive = TRUE, showWarnings = FALSE)
n <- 0
walk <- function(o, nm) {
  if (inherits(o, "ggplot")) {
    f <- file.path(out, paste0(pre, "_", gsub("[^A-Za-z0-9_]+", "_", nm), ".pdf"))
    ok <- tryCatch({ ggsave(f, o, width = wd, height = ht, device = cairo_pdf, family = "Arial"); TRUE },
                   error = function(e) { unlink(f); cat("SKIPPED", nm, "(not standalone:", conditionMessage(e), ")\n"); FALSE })
    n <<- n + ok
  } else if (is.list(o) && !is.data.frame(o)) for (k in names(o)) if (nzchar(k)) walk(o[[k]], if (nzchar(nm)) paste(nm, k, sep = "_") else k)
}
suppressWarnings(suppressMessages(walk(x, "")))
cat(n, "panel PDFs written to", out, "\n")
