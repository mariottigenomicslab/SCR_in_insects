#!/usr/bin/env Rscript
# =============================================================================
# Suppl. Fig. S50 data: per gene x Ribo-seq sample TE for the two stop-region panels, from c10_stop_region_counts.py.
# Category: figure data of the revised paper (corrected processing; user decision 2026-12-04).
# Port of TE_calculation.R (read with approval, not copied):
#   last9        l.3330-3421: log2((last-9-nt raw P-site count + 1e-7) / (RNA FPKM of the main ORF + 1)); rows kept only if
#                count > 0, Ribo main-ORF FPKM > 0 and RNA main-ORF FPKM > 0. Main-ORF FPKMs = ribo_expr / rna_expr of the
#                version's TE_with_SCR.tsv (paired libraries, group_TE).
#   around_stop  l.540-620 + 960-972: 63-nt region counts of all TE libraries (Ribo + RNA) -> rows with any count > 0 ->
#                DGEobj.utils::convertCounts(unit "fpkm", geneLength 63, normalize "tmm") -> TE = Ribo FPKM / RNA FPKM per
#                pair, NA dropped, Inf set to 0 (as v1) -> log2(TE + 1e-6). The per-gene aggregation of the published panel
#                was not located in TE_calculation.R; the canonical-CDS panel's (mean of log2 per gene and SCR status) is used.
# SCR status, tier and gene come from TE_with_SCR.tsv (Fig. 5 heatmap matrix of the version).
# Usage: Rscript --vanilla workflow/scripts/s50_region_te.R <counts_dir> <metadata.tsv> <TE_with_SCR.tsv> <out.tsv>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
args <- commandArgs(TRUE); stopifnot(length(args) == 4); cdir <- args[1]; out <- args[4]
if (file.exists(out)) stop("exists, refusing to overwrite: ", out)
meta <- read.delim(args[2]) %>% filter(!is.na(group_TE), !(group_TE %in% c(19, 20, 21, 56:61)))
te <- read.delim(args[3]) %>% filter(orf == "main_orf") %>%
  select(gene_ID, transcript_id, sample, rna_sample, ribo_expr, rna_expr, SCR_detected, tier_group)
smp <- read.delim(file.path(cdir, "samples.tsv"))
cnt <- bind_rows(lapply(seq_len(nrow(smp)), function(i)
  read.delim(file.path(cdir, paste0(smp$project[i], "__", smp$sample[i], ".tsv"))) %>% mutate(lib = smp$sample[i], type = smp$library_type[i])))
# ---- last 9 nt ----
l9 <- cnt %>% filter(type == "ribo", !is.na(last9_psite)) %>% select(transcript_id, sample = lib, last9_psite) %>%
  inner_join(te, by = c("transcript_id", "sample")) %>%
  filter(last9_psite > 0, ribo_expr > 0, rna_expr > 0) %>%
  mutate(panel = "last9", log2_te = log2((last9_psite + 1e-7) / (rna_expr + 1)))
# ---- -30..+30 around stop ----
mat <- cnt %>% filter(!is.na(region63)) %>% select(transcript_id, lib, region63) %>%
  pivot_wider(names_from = lib, values_from = region63) %>% as.data.frame()
rownames(mat) <- mat$transcript_id; mat <- as.matrix(mat[, intersect(meta$Custom.file.name, colnames(mat))])
mat <- mat[rowSums(mat > 0) >= 1, ]
# FIG5_TE_NORM (as fig5_te_table.R): joint = as v1 (default); separate = TMM within Ribo-seq and within RNA-seq (DECISIONS S28); none = FPKM
te_norm <- Sys.getenv("FIG5_TE_NORM", "joint"); stopifnot(te_norm %in% c("joint", "separate", "none"))
f1 <- function(m, nz) DGEobj.utils::convertCounts(m, unit = "fpkm", geneLength = rep(63, nrow(m)), log = FALSE, normalize = nz)
if (te_norm == "separate") {
  lt <- smp$library_type[match(colnames(mat), smp$sample)]; stopifnot(!anyNA(lt))
  fpkm <- do.call(cbind, lapply(split(colnames(mat), lt), function(k) f1(mat[, k], "tmm")))[, colnames(mat)]
} else fpkm <- f1(mat, if (te_norm == "joint") "tmm" else "none")
fl <- as.data.frame(fpkm) %>% mutate(transcript_id = rownames(fpkm)) %>%
  pivot_longer(-transcript_id, names_to = "Custom.file.name", values_to = "expression") %>%
  inner_join(meta %>% select(Custom.file.name, Library.type, group_TE), by = "Custom.file.name")
pairs <- fl %>% group_by(group_TE, transcript_id) %>%
  summarise(sample = Custom.file.name[Library.type == "ribo"][1], ribo = expression[Library.type == "ribo"][1],
            rna = expression[Library.type == "rna"][1], .groups = "drop") %>%
  mutate(TE = ribo / rna) %>% filter(!is.na(TE)) %>% mutate(TE = ifelse(is.infinite(TE), 0, TE))
st <- pairs %>% inner_join(te %>% select(-ribo_expr, -rna_expr), by = c("transcript_id", "sample")) %>%
  mutate(panel = "around_stop", log2_te = log2(TE + 1e-6))
res <- bind_rows(l9 %>% select(gene_ID, transcript_id, sample, panel, log2_te, SCR_detected, tier_group),
                 st %>% select(gene_ID, transcript_id, sample, panel, log2_te, SCR_detected, tier_group))
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message("written ", out, ": ", paste(names(table(res$panel)), table(res$panel), collapse = ", "))
