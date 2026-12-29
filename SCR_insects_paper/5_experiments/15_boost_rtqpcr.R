# RT-qPCR + Rluc "boosting" figure, from the per-replicate table.
# Runs rtqpcr_original/SCR_boost_luc_vs_mRNA_paired.R with only these changes: package loading (no tidyverse/readr in
# the project library) and input/output paths. Input: data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv
# Output: <out_dir>. RELEASE COPY of workflow/figures/suppl_wetlab/l30_rtqpcr_boost.R (paths are arguments).
# Usage: Rscript --vanilla 15_boost_rtqpcr.R <HEK_vs_S2_per_replicate.csv> <rtqpcr_original/SCR_boost_luc_vs_mRNA_paired.R> <out_dir>
# Methodological change (author decision 2026-12-11): mRNA = 2^(Cq_GFP - Cq_Rluc), normalised to the co-transfected
# GFP transfection control only (script as found also divided by the reference genes).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(stringr); library(ggplot2); library(tibble); library(patchwork)})
read_csv  <- function(f, col_types = NULL) read.csv(f, colClasses = c(construct = "character"))
write_csv <- function(x, f) write.csv(x, f, row.names = FALSE)
cols <- function(...) NULL
a15 <- commandArgs(TRUE); stopifnot(length(a15) == 3)
src <- readLines(a15[2])
src <- sub("^library\\((tidyverse|patchwork)\\)$", "", src)
src <- sub('^in_file <- .*', paste0('in_file <- "', a15[1], '"'), src)
src <- sub('^out_dir <- .*', paste0('out_dir <- "', a15[3], '"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)'), src)
i <- grep("mrna  = 2^(Cq_HKgeo - Cq_Rluc + Cq_GFP)", src, fixed = TRUE); stopifnot(length(i) == 1)
src[i] <- "    mrna  = 2^(Cq_GFP - Cq_Rluc)"
# Methodological change (authors, 2026-12-22): each replicate is divided by the ARITHMETIC mean of the sense replicates, as in
# Fig. 6A (the script as found used the geometric mean). Applies to Rluc and mRNA; the tests are unchanged.
i <- grep("Rluc = rluc / gmean(rluc[sense])", src, fixed = TRUE); j <- grep("mRNA = mrna / gmean(mrna[sense])", src, fixed = TRUE)
stopifnot(length(i) == 1, length(j) == 1)
src[i] <- sub("gmean(", "mean(", src[i], fixed = TRUE); src[j] <- sub("gmean(", "mean(", src[j], fixed = TRUE)
# Methodological change (authors, 2026-12-22): stop vs FS Wilcoxon on log2 ratios, as in Fig. 6A (was on untransformed ratios).
i <- grep("p_wilcoxon_signed_rank = wilcox.test(FS, stop, paired = TRUE,", src, fixed = TRUE); stopifnot(length(i) == 1)
src[i] <- sub("wilcox.test(FS, stop,", "wilcox.test(log2(FS), log2(stop),", src[i], fixed = TRUE)
eval(parse(text = src))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
