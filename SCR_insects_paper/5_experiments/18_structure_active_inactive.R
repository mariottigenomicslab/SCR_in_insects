# Supplementary Figure S37, numbers: predicted RNA structure and stop codon context of active vs inactive screen elements.
# Definitions (identical to 4_caryy_motif.R):
#   tested elements = non-control structures with a mediumVSlow2 p-value in both replicates (1,095)
#   active element  = screen hit (FDR < 0.1, log2 median FC > 0, both replicates; T9 p-values, theta fixed) (27)
# Folding (fixed before looking at results):
#   every dm6 insert carrying the native stop codon (no "alternative stop"; 129 nt; both stop-mutation patterns
#   when present) is folded alone with ViennaRNA RNAfold -p (37 C, default parameters). Per element, values are
#   averaged over its native-stop dm6 inserts. Positions are relative to the stop codon (+1..+3 = stop).
#   pairing probability of nt i = sum_j P(i,j) from the partition function; MFE pairing = paired in MFE structure.
# Unit of analysis = GENE (element level kept as sensitivity):
#   active gene   = >= 1 active element; value = mean over its ACTIVE elements only
#   inactive gene = no active element;    value = mean over all its tested elements
#   (the earlier gene-level sensitivity averaged ALL elements of a gene, so the inactive elements of 9 of the 21
#   active genes diluted the signal: T3 P = 0.054 -> 0.002 with the definition above; kept as p_gene_all_elements.)
# Tests (two-sided Wilcoxon rank-sum, active vs inactive genes):
#   T1 MFE (kcal/mol); T2 ensemble free energy; T3 mean pairing probability over +13..+22 (window fixed
#   beforehand); T4 same in MFE structure.
#   Sensitivity: (a) element level (27 vs 1,068 elements); (b) element level adjusted for element location
#   (rank regression: rank(y) ~ active + location); (c) one random element per gene (1,000 draws; median P).
#   Descriptive positional scan -20..+100 at gene level with BH correction across positions (exploratory).
# Outputs: <out>/structure_{fold_per_element,fold_per_gene,positional_per_gene}.tsv.gz, structure_active_inactive_tests.tsv,
#   structure_positional_scan.tsv, motif_nested_gene_counts.tsv (panel D)
# Needs ViennaRNA RNAfold (paper: 2.x, version written to the sessionInfo file); environment variable RNAFOLD = its path if it is not on the PATH.
# Usage: Rscript --vanilla 18_structure_active_inactive.R <data_dir with T9_screen.tsv.gz> <stats_dir of step 5> <out_dir>
suppressMessages({library(dplyr); library(tidyr)})
a18 <- commandArgs(TRUE); if (length(a18) != 3) stop("usage: Rscript 18_structure_active_inactive.R <data_dir> <stats_dir> <out_dir>")
st <- a18[2]; out_dir <- a18[3]; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
rnafold <- unname(Sys.which(Sys.getenv("RNAFOLD", "RNAfold")))
if (!nzchar(rnafold)) stop("RNAfold not found: install ViennaRNA, or set the environment variable RNAFOLD to the path of RNAfold")
r  <- read.delim(file.path(st, "codon_rt_analysis_asrun.tsv"))
h  <- read.delim(file.path(st, "screen_hits_asrun.tsv")) %>% filter(comp == "mediumVSlow2", p_form == "fdr_theta_fixed")
T9 <- read.delim(file.path(a18[1], "T9_screen.tsv.gz"), stringsAsFactors = FALSE)

ctrl   <- unique(T9$structure_id[T9$is_control != "no"])
tested <- r %>% filter(comp == "mediumVSlow2") %>% group_by(structure_id) %>%
  summarise(ok = n() == 2 & all(!is.na(p_theta_fixed)), .groups = "drop") %>%
  filter(ok, !structure_id %in% ctrl) %>% pull(structure_id)

ins <- T9 %>% filter(structure_id %in% tested, species == "dm6", !grepl("alternative stop", comment)) %>%
  mutate(i = current_stop_codon_index, stop = substr(nt_seq, i + 1, i + 3), seq_n = row_number()) %>%
  select(seq_n, structure_id, gene_ID, location, nt_seq, i, stop, mutation_pattern)
stopifnot(all(ins$stop %in% c("TAA", "TAG", "TGA")), setequal(unique(ins$structure_id), tested))
cat("tested elements:", length(tested), " native-stop dm6 inserts folded:", nrow(ins), "\n")

# ---- fold (scratch files in the temporary folder, removed at the end) ----
wd <- tempfile("rnafold_"); dir.create(wd)
fa <- file.path(wd, "in.fa")
writeLines(paste0(">s", ins$seq_n, "\n", gsub("T", "U", ins$nt_seq)), fa)
old <- setwd(wd); out <- system2(rnafold, c("-p", "--noPS", "-i", "in.fa"), stdout = TRUE); setwd(old)
hdr <- grep("^>", out)
stopifnot(length(hdr) == nrow(ins))
mfe_line <- out[hdr + 2]; ens_line <- out[hdr + 3]
mfe_db  <- sub(" .*", "", mfe_line)
mfe     <- as.numeric(sub(".*\\(\\s*(-?[0-9.]+)\\)\\s*$", "\\1", mfe_line))
ens     <- as.numeric(sub(".*\\[\\s*(-?[0-9.]+)\\]\\s*$", "\\1", ens_line))
L <- nchar(ins$nt_seq[1]); stopifnot(all(nchar(ins$nt_seq) == L), all(nchar(mfe_db) == L), !anyNA(mfe), !anyNA(ens))

pp <- t(sapply(ins$seq_n, function(k) {            # per-nt pairing probability from the dot plot (sqrt(p) ubox)
  dp <- readLines(file.path(wd, paste0("s", k, "_dp.ps")))
  u  <- grep(" ubox$", dp, value = TRUE); u <- u[grepl("^[0-9]+ [0-9]+ [0-9.eE-]+ ubox$", u)]
  m  <- do.call(rbind, strsplit(u, " ")); a <- as.integer(m[, 1]); b <- as.integer(m[, 2]); p <- as.numeric(m[, 3])^2
  v <- numeric(L)
  for (z in seq_along(a)) { v[a[z]] <- v[a[z]] + p[z]; v[b[z]] <- v[b[z]] + p[z] }
  pmin(v, 1)
}))
unlink(wd, recursive = TRUE)

# ---- per-position table relative to stop (+1 = first stop nt) ----
pos <- lapply(seq_len(nrow(ins)), function(k) {
  x <- seq_len(L); data.frame(seq_n = ins$seq_n[k], rel = x - ins$i[k],
                              bpp = pp[k, ], mfe_paired = as.integer(strsplit(mfe_db[k], "")[[1]] != "."))
}) %>% bind_rows()
win <- pos %>% filter(rel >= 13, rel <= 22) %>% group_by(seq_n) %>%
  summarise(n_win = n(), bpp_13_22 = mean(bpp), mfe_paired_13_22 = mean(mfe_paired), .groups = "drop") %>%
  filter(n_win == 10)                                  # inserts whose stop lies < 22 nt from the 3' end are NA

el <- ins %>% mutate(mfe = mfe, ens = ens) %>% left_join(win, by = "seq_n") %>%
  group_by(structure_id, gene_ID, location) %>%
  summarise(n_inserts = n(), mfe = mean(mfe), ens = mean(ens), bpp_13_22 = mean(bpp_13_22, na.rm = TRUE),
            mfe_paired_13_22 = mean(mfe_paired_13_22, na.rm = TRUE), .groups = "drop") %>%
  mutate(across(c(bpp_13_22, mfe_paired_13_22), ~ ifelse(is.nan(.x), NA, .x))) %>%
  mutate(active = structure_id %in% h$structure_id)
stopifnot(nrow(el) == length(tested))
cat("active:", sum(el$active), " inactive:", sum(!el$active), "\n")
write.table(el, gzfile(file.path(out_dir, "structure_fold_per_element.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- gene-level values (primary unit; see header) ----
# gene activity is fixed from all tested elements BEFORE dropping missing values, so an active gene whose active
# elements lack a value is set to NA (excluded), never re-labelled inactive.
vars <- c(T1_mfe = "mfe", T2_ensemble_energy = "ens", T3_pairing_prob_13_22 = "bpp_13_22", T4_mfe_paired_13_22 = "mfe_paired_13_22")
gene_act <- el %>% group_by(gene_ID) %>% summarise(gene_active = any(active), .groups = "drop")
el <- el %>% left_join(gene_act, by = "gene_ID")
gmean <- function(x, a, ga) { k <- if (ga) a else rep(TRUE, length(a)); m <- mean(x[k], na.rm = TRUE); if (is.nan(m)) NA_real_ else m }
gene <- el %>% group_by(gene_ID, gene_active) %>%
  summarise(n_elements = n(), n_active_elements = sum(active),
            across(all_of(unname(vars)), ~ gmean(.x, active, first(gene_active))), .groups = "drop")
write.table(gene, gzfile(file.path(out_dir, "structure_fold_per_gene.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("genes: active", sum(gene$gene_active), " inactive", sum(!gene$gene_active), "\n")

# ---- tests ----
set.seed(20261218)
res <- bind_rows(lapply(names(vars), function(nm) {
  v <- vars[[nm]]
  gg <- gene[!is.na(gene[[v]]), ]
  wg <- wilcox.test(gg[[v]][gg$gene_active], gg[[v]][!gg$gene_active], exact = FALSE)
  e  <- el[!is.na(el[[v]]), ]
  w  <- wilcox.test(e[[v]][e$active], e[[v]][!e$active], exact = FALSE)
  rk <- summary(lm(rank(e[[v]]) ~ e$active + e$location))$coefficients["e$activeTRUE", ]
  ea <- e %>% group_by(gene_ID) %>% summarise(y = mean(.data[[v]]), a = any(active), .groups = "drop")   # earlier (diluted) gene level
  wa <- wilcox.test(ea$y[ea$a], ea$y[!ea$a], exact = FALSE)
  pool <- e %>% filter(!gene_active | active)          # active genes: their active elements; inactive genes: all elements
  idx <- split(seq_len(nrow(pool)), pool$gene_ID); ga <- pool$gene_active[vapply(idx, `[`, 1L, 1L)]
  pr <- replicate(1000, { k <- vapply(idx, function(i) i[sample.int(length(i), 1L)], 1L); y <- pool[[v]][k]
                          wilcox.test(y[ga], y[!ga], exact = FALSE)$p.value })
  data.frame(test = nm,
             median_active_genes = median(gg[[v]][gg$gene_active]), median_inactive_genes = median(gg[[v]][!gg$gene_active]),
             n_genes_active = sum(gg$gene_active), n_genes_inactive = sum(!gg$gene_active), p_gene_level = signif(wg$p.value, 3),
             p_random_element_median = signif(median(pr), 3), frac_random_element_p05 = mean(pr < 0.05),
             median_active_elements = median(e[[v]][e$active]), median_inactive_elements = median(e[[v]][!e$active]),
             n_active = sum(e$active), n_inactive = sum(!e$active), p_element_level = signif(w$p.value, 3),
             p_element_location_adjusted = signif(rk[["Pr(>|t|)"]], 3), p_gene_all_elements = signif(wa$p.value, 3))
}))
res <- res %>% mutate(across(starts_with("median"), ~ signif(.x, 4)))
write.table(res, file.path(out_dir, "structure_active_inactive_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
cat("\nlocation x active:\n"); print(table(el$location, el$active))

# ---- descriptive positional scan at gene level ----
pe <- pos %>% left_join(ins %>% select(seq_n, structure_id), by = "seq_n") %>%
  group_by(structure_id, rel) %>% summarise(bpp = mean(bpp), .groups = "drop") %>%
  left_join(el %>% select(structure_id, gene_ID, active, gene_active), by = "structure_id") %>%
  filter(rel >= -20, rel <= 100, !gene_active | active) %>%
  group_by(gene_ID, gene_active, rel) %>% summarise(bpp = mean(bpp), .groups = "drop")
scan <- pe %>% group_by(rel) %>%
  summarise(n_active = sum(gene_active), n_inactive = sum(!gene_active),
            mean_active = mean(bpp[gene_active]), mean_inactive = mean(bpp[!gene_active]),
            se_active = sd(bpp[gene_active]) / sqrt(sum(gene_active)), se_inactive = sd(bpp[!gene_active]) / sqrt(sum(!gene_active)),
            p = if (sum(gene_active) >= 10) wilcox.test(bpp[gene_active], bpp[!gene_active], exact = FALSE)$p.value else NA_real_,
            .groups = "drop") %>% mutate(fdr_bh = p.adjust(p, "BH"))
write.table(scan %>% mutate(across(where(is.double), ~ signif(.x, 4))), file.path(out_dir, "structure_positional_scan.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\npositions with BH FDR < 0.05:", paste(scan$rel[which(scan$fdr_bh < 0.05)], collapse = ","), "\n")

# ---- per-gene positional values for the figure (drawn by 19_structure_figure.R) ----
write.table(pe %>% mutate(bpp = signif(bpp, 4)), gzfile(file.path(out_dir, "structure_positional_per_gene.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo(), cat("RNAfold:", system2(rnafold, "--version", stdout = TRUE), "\n")),
           file.path(out_dir, "structure_active_inactive_sessionInfo.txt"))

# ---- panel D: is CARYY (4_caryy_motif.R) more than C at +4? Nested contexts, gene level (same genes) ----
# C4 = C at +4; CA = CA at +4..+5; CARYY = motif tested in 4_caryy_motif.R; CARYYA = canonical TMV-like motif (+4..+9).
# Also: logistic regression at element level, active ~ CARYY + C4 + location (location = element position class).
ctx9 <- T9 %>% filter(structure_id %in% tested, species == "dm6", !grepl("alternative stop", comment)) %>%
  mutate(i = current_stop_codon_index, ctx = substr(nt_seq, i + 4, i + 9)) %>%
  distinct(structure_id, gene_ID, location, ctx) %>% mutate(hit = structure_id %in% h$structure_id)
stopifnot(!any(duplicated(ctx9$structure_id)), nrow(ctx9) == length(tested))
pat <- c(C4 = "^C", CA = "^CA", CARYY = "^CA[AG][CT][CT]", CARYYA = "^CA[AG][CT][CT]A")
for (m in names(pat)) ctx9[[m]] <- grepl(pat[[m]], ctx9$ctx)
g9 <- ctx9 %>% group_by(gene_ID) %>% summarise(active = any(hit), across(all_of(names(pat)), any), .groups = "drop")
nest <- bind_rows(lapply(names(pat), function(m) {
  tb <- table(factor(g9$active, c(TRUE, FALSE)), factor(g9[[m]], c(TRUE, FALSE))); ft <- fisher.test(tb)
  data.frame(motif = m, active_with = tb[1, 1], active_genes = sum(tb[1, ]), inactive_with = tb[2, 1],
             inactive_genes = sum(tb[2, ]), fisher_p = signif(ft$p.value, 3), odds_ratio = signif(unname(ft$estimate), 3)) }))
c4 <- g9 %>% filter(C4); tb <- table(factor(c4$active, c(TRUE, FALSE)), factor(c4$CARYY, c(TRUE, FALSE)))
nest <- rbind(nest, data.frame(motif = "CARYY_within_C4_genes", active_with = tb[1, 1], active_genes = sum(tb[1, ]),
                               inactive_with = tb[2, 1], inactive_genes = sum(tb[2, ]),
                               fisher_p = signif(fisher.test(tb)$p.value, 3), odds_ratio = signif(unname(fisher.test(tb)$estimate), 3)))
lr <- coef(summary(glm(hit ~ CARYY + C4 + location, data = ctx9, family = binomial)))
nest$note <- ""; nest$note[nest$motif == "CARYY"] <- sprintf("element-level logistic, adjusted for C4 and location: CARYY P = %.2g; C4 P = %.2g",
                                                             lr["CARYYTRUE", 4], lr["C4TRUE", 4])
write.table(nest, file.path(out_dir, "motif_nested_gene_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(nest)
