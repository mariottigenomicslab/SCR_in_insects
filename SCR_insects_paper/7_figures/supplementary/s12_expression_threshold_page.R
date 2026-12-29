# Suppl. Fig. S12 (expression threshold for SCR detectability) in the published layout.
# Data: the unchanged lines of fig5_v1/fig5_upstream_clustering.R up to its S12 by-product (same objects as the Fig. 5 run).
# Usage (release folder): Rscript --vanilla 7_figures/supplementary/s12_expression_threshold_page.R <UP_DIR> <REF_DIR> <tiers> <exclude libs> <out_dir>
args <- commandArgs(TRUE); stopifnot(length(args) == 5)
UP_DIR <- normalizePath(args[1]); REF_DIR <- normalizePath(args[2]); FIG5_TB <- as.numeric(strsplit(args[3], ",")[[1]])
EXCLUDE_LIBS <- strsplit(args[4], ",")[[1]]; out <- args[5]
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
src <- readLines("7_figures/figure5/fig5_upstream_clustering.R")
a <- grep("^suppressPackageStartupMessages", src)[1]; b <- grep("^ggsave\\(\"thresholds_for_signle", src); stopifnot(length(b) == 1)
wd <- tempfile("s34_", tmpdir = Sys.getenv("TMPDIR", "tmp")); dir.create(wd, recursive = TRUE)
owd <- setwd(wd); pdf(NULL); FIG5_K_GENES <- 8L; FIG5_K_SAMPLES <- 5L
eval(parse(text = src[a:b])); dev.off(); setwd(owd)
suppressPackageStartupMessages(library(patchwork))

lv  <- c("Conserved & non detected", "Conserved & detected", "non conserved & nondetected", "non conserved & detected")
lab <- c("Conserved & SCR -", "Conserved & SCR +", "non conserved & SCR -", "non conserved & SCR +")
col <- c("#b9ddb1", "#1d700f", "grey", "grey20")
d <- as.data.frame(df_plot)[, intersect(c("transcript_id", "Custom.file.name", "expression_main_orf", "log_expr", "group"), names(df_plot))]
d <- d[d$group %in% lv, ]; d$group <- factor(d$group, levels = lv, labels = lab)
write.table(d, file.path(out, "S12_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
num <- do.call(rbind, lapply(lab, function(g) { x <- d$expression_main_orf[d$group == g]
  data.frame(group = g, n = length(x), percent_FPKM_above_10 = round(100 * mean(x > 10, na.rm = TRUE), 1)) }))
write.table(num, file.path(out, "S12_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(num)

xl <- expression(log[10]*"FPKM(Canonical CDS)")
vl <- geom_vline(xintercept = 1, linetype = "dashed", colour = "darkred", linewidth = 1.3)
th <- theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"))
left <- ggplot(d, aes(log_expr, group, fill = group)) + geom_density_ridges(alpha = 0.6, scale = 1.2, colour = "black", linewidth = 0.3) +
  vl + scale_fill_manual(values = setNames(col, lab), guide = "none") + coord_cartesian(xlim = c(-3, 3)) +
  labs(x = xl, y = "Density") + th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
right <- ggplot(d, aes(log_expr, colour = group)) + stat_ecdf(linewidth = 1, key_glyph = "path") + vl +
  scale_colour_manual(values = setNames(col, lab), name = NULL) + coord_cartesian(xlim = c(-3, 3)) +
  labs(x = xl, y = "Cumulative density") + th
p <- (left | right) + plot_layout(guides = "collect") & theme(legend.position = "top",
  legend.box.background = element_rect(colour = "black"), legend.text = element_text(size = 11))
p <- p & guides(colour = guide_legend(nrow = 2, byrow = TRUE))
f <- file.path(out, "S12_V06_unique_without_Chen")
ggsave(paste0(f, ".pdf"), p, width = 5.6, height = 3.9); ggsave(paste0(f, ".png"), p, width = 5.6, height = 3.9, dpi = 200)
writeLines(capture.output(sessionInfo()), file.path(out, "S12_sessionInfo.txt"))
