#!/usr/bin/env Rscript
# Export the sheets of the published Supplementary Tables (bioRxiv v1, media-2.xlsx) that hold original metadata or
# measurements, as tab-separated text, cell by cell (no header handling, no type conversion; line breaks and tabs
# inside a cell become one space). Writes CHECKSUMS.md5 (source workbook and every export).
# Usage: Rscript --vanilla export_from_published_xlsx.R <media-2.xlsx> <out_dir>
a <- commandArgs(TRUE); stopifnot(length(a) == 2); xl <- a[1]; out <- a[2]
sheets <- c(captions = "Index and captions", T1 = "Supplementary Table T1", T8 = "Supplementary Table T8",
            T10 = "Supplementary Table T10", T11 = "Supplementary Table T11", T12 = "Supplementary Table T12")
for (n in names(sheets)) {
  x <- as.data.frame(suppressMessages(readxl::read_excel(xl, sheets[[n]], col_names = FALSE, col_types = "text")))
  x[] <- lapply(x, function(v) gsub("[\t\r\n]+", " ", v))
  write.table(x, file.path(out, paste0(n, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, na = "")
  cat(n, nrow(x), "rows x", ncol(x), "columns\n")
}
# ---- reporter screen: T9 split into inputs (counts + insert annotation) and the published statistics (check only);
# T7 = the authors' record of the selected hits and their validation (manual columns Assay, Status, Cluster)
tab <- function(sheet, first) {                       # table below the free-text caption, as text
  x <- as.data.frame(suppressMessages(readxl::read_excel(xl, sheet, col_names = FALSE, col_types = "text", .name_repair = "minimal")))
  h <- which(x[[1]] == first)[1]; nm <- unlist(x[h, ]); y <- x[(h + 1):nrow(x), !is.na(nm)]; names(y) <- nm[!is.na(nm)]
  y <- y[rowSums(!is.na(y)) > 0, ]; y[] <- lapply(y, function(v) gsub("[\t\r\n]+", " ", v)); y }
wr <- function(x, file) { con <- if (grepl("gz$", file)) gzfile(file.path(out, file), "w") else file(file.path(out, file), "w")
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = ""); close(con); cat(file, nrow(x), "x", ncol(x), "\n") }
t9 <- tab("Supplementary Table T9", "structure_id")
stat <- grep("^(p|log2mfc|fdr)_rep", names(t9), value = TRUE)
derived <- c(grep("^(norm_|reads_allbin|logFC_)", names(t9), value = TRUE), stat)
wr(t9[, setdiff(names(t9), derived)], "T9_inputs.tsv.gz")
wr(t9[, c("structure_id", "nt_seq_id", stat)], "T9_published_statistics.tsv.gz")
wr(tab("Supplementary Table T7", "Assay"), "T7_curation.tsv")
f <- c(file.path(out, paste0(names(sheets), ".tsv")), file.path(out, c("T7_curation.tsv", "T9_inputs.tsv.gz", "T9_published_statistics.tsv.gz")))
writeLines(sprintf("%s  %s", unname(tools::md5sum(c(xl, f))), basename(c(xl, f))), file.path(out, "CHECKSUMS.md5"))
