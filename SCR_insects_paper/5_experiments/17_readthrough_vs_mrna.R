# Supplementary Figure S43: stop codon readthrough vs reporter mRNA abundance in S2 and HEK293 cells.
# Input: 1_input_data/metadata/readthrough_vs_mRNA_per_replicate.csv (72 replicates).
#   readthrough (% of sense) = 100 * (Fluc/Rluc) / geometric mean of Fluc/Rluc of the sense (CGA) replicates, per cell line
#     and reporter set (recomputed here; equals the file's RT_pct)
#   reporter mRNA = 2^(Cq_HK - Cq_Rluc), Cq_HK = mean Cq of the two reference genes (= geometric mean of their quantities;
#     Gapdh2 + alphaTub84B in S2, GAPDH + GUSB in HEK293). Authors' decision: reference genes, not GFP (Figure 6 uses GFP).
# Plotted (as in the legend): SCR inserts with UGA (blue), their frameshift UAAA controls (red), no-insert stop reporters
# (UAA/UGA/UAG; open grey triangles). Sense constructs are the 100 % reference and are not plotted. AUG-mutant (M-) and
# intact (M+) Adgf-A constructs share the symbol. 2 HEK293 no-insert replicates without Cq are dropped.
# Usage: Rscript --vanilla 17_readthrough_vs_mrna.R <readthrough_vs_mRNA_per_replicate.csv> <out_dir>
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
a <- commandArgs(TRUE); stopifnot(length(a) == 2); inp <- a[1]
out <- a[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
name <- "S43_readthrough_vs_mrna"
fs <- 8; tick <- 7
M <- read.csv(inp, colClasses = c(construct = "character"))
stopifnot(nrow(M) == 72)
M <- M %>% group_by(cell, set) %>%
  mutate(rt = 100 * (fluc / rluc) / exp(mean(log((fluc / rluc)[construct == "CGA"])))) %>% ungroup()
stopifnot(max(abs(M$rt - M$RT_pct)) < 1e-8)
d <- M %>% filter(construct != "CGA", !is.na(Cq_Rluc)) %>%
  mutate(log2_mrna = Cq_HK - Cq_Rluc,
         class = factor(case_when(set == "no insert" ~ "no insert, UAA/UGA/UAG",
                                  grepl("^TGA", construct) ~ "SCR element, UGA",
                                  grepl("^TAAA", construct) ~ "SCR element, frameshift (UAAA)"),
                        c("SCR element, UGA", "SCR element, frameshift (UAAA)", "no insert, UAA/UGA/UAG")),
         element = factor(ifelse(set == "no insert", "none", set), c("Adgf-A", "yem", "none")),
         cell = factor(cell, c("S2", "HEK293")))
stopifnot(!anyNA(d$class), nrow(d) == 72 - 18 - 2)
write.table(d %>% select(cell, set, construct, rep, fluc, rluc, readthrough_pct = rt, Cq_Rluc, Cq_HK, log2_mrna, class),
            file.path(out, paste0(name, "_data.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cl <- M %>% filter(!is.na(Cq_Rluc)) %>% group_by(cell) %>% summarise(n = n(), mean_log2_mrna = mean(Cq_HK - Cq_Rluc), .groups = "drop")
gap <- diff(cl$mean_log2_mrna[match(c("S2", "HEK293"), cl$cell)])
write.table(transform(cl, difference_HEK293_minus_S2 = gap), file.path(out, paste0(name, "_cell_line_means.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
# Style as Figure 6: Arial, text 8 pt / ticks 7 pt, theme_classic, codon colours of
# Figure 6 (UGA #2177b3, FS #c22b08), bold cell-line labels, boxed legends at the right, gene names in italics,
# lower-case axis titles. Symbols as in the legend: open grey triangles = no insert; circles Adgf-A, squares yem.
cols <- c("SCR element, UGA" = "#2177b3", "SCR element, frameshift (UAAA)" = "#c22b08", "no insert, UAA/UGA/UAG" = "grey55")
x0 <- cl$mean_log2_mrna[cl$cell == "S2"]; x1 <- cl$mean_log2_mrna[cl$cell == "HEK293"]; ya <- 0.5
p <- ggplot(d, aes(log2_mrna, rt)) +
  annotate("segment", x = x0, xend = x1, y = ya, yend = ya, linewidth = 0.3,
           arrow = arrow(ends = "both", length = unit(3.5, "pt"), type = "closed")) +
  annotate("text", x = (x0 + x1) / 2, y = ya * 1.2, label = sprintf("~%.0f cycles", gap), size = fs / .pt, family = "Arial") +
  annotate("text", x = c(x0, x1), y = 60, label = c("S2", "HEK293"), size = fs / .pt, fontface = "bold", family = "Arial") +
  geom_point(aes(colour = class, shape = element), size = 1.5, stroke = 0.5) +
  scale_colour_manual(values = cols, labels = c("UGA", "FS (UAAA)", "no insert\n(UAA, UGA, UAG)"), name = "Stop codon") +
  scale_shape_manual(values = c("Adgf-A" = 16, "yem" = 15, "none" = 2), breaks = c("Adgf-A", "yem"),
                     labels = c(expression(italic("Adgf-A")), expression(italic("yem"))), name = "SCR element") +
  scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 20, 50), labels = c("0.5", "1", "2", "5", "10", "20", "50"), limits = c(0.42, 70)) +
  scale_x_continuous(breaks = seq(-6, 8, 2)) +
  labs(x = expression("reporter mRNA, log"[2] * " relative to reference genes"),
       y = "readthrough, Fluc/Rluc (% of sense)") +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = c(16, 16, 2))),
         shape = guide_legend(order = 2, override.aes = list(colour = "black"))) +
  theme_classic(base_size = fs, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = tick), axis.title = element_text(size = fs),
        plot.margin = margin(2, 2, 2, 2), legend.position = "right", legend.text = element_text(size = fs),
        legend.title = element_text(size = fs), legend.key.size = unit(9, "pt"), legend.spacing.y = unit(3, "pt"),
        legend.background = element_rect(colour = "black", linewidth = 0.4), legend.margin = margin(3, 4, 3, 4))
w <- 120 / 25.4; h <- 75 / 25.4
ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
writeLines(capture.output(sessionInfo()), file.path(out, paste0(name, "_sessionInfo.txt")))
print(cl); cat("gap (cycles):", round(gap, 2), "\n")
