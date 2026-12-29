# Supplementary Figure S9: effect of ribosome-footprint coverage on SCR classification.
# Plots the coverage-thinning summary (s09_coverage_thinning.R); nothing is fitted or recomputed.
#   One panel: sensitivity and specificity
#   (call = probability >= 0.5) of GBM / LR / NNET on classifiable copies vs their median canonical-CDS density.
#   Dashed line: CDS density cut-off 1e-3 (non-conserved genes). Point labels: % of footprints retained.
# Usage: Rscript --vanilla 6_robustness_analyses/s09_coverage_thinning_page.R <detection_limit_summary.tsv> <out_dir>
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); stopifnot(length(args) == 2); out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
s <- read.delim(args[1]) %>% mutate(model = factor(model, c("GBM", "LR", "NNET")))
dens <- s %>% distinct(factor, pct_reads_kept, median_cds_density_classifiable)
stopifnot(nrow(dens) == 7)
MODEL_COL <- c(GBM = "#F8766D", LR = "#00BA38", NNET = "#619CFF")          # as Suppl. Fig. S3
xs <- scale_x_log10(breaks = 10^(-4:-1), labels = c(expression(10^-4), expression(10^-3), expression(10^-2), expression(10^-1)),
                    limits = c(1.5e-4, 2.5e-2))
cut <- geom_vline(xintercept = 1e-3, linetype = "dashed", colour = "grey35", linewidth = 0.4)
th <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(colour = "black"), legend.position = "top", legend.title = element_blank(),
        legend.key.size = unit(3, "mm"), plot.tag = element_text(size = 11, face = "bold"))
lab_pct <- geom_label(data = dens, aes(median_cds_density_classifiable, y = Inf, label = paste0(pct_reads_kept, "%")),
                      inherit.aes = FALSE, vjust = 1, size = 1.8, colour = "grey30", fill = "white", linewidth = 0,
                      label.padding = unit(0.3, "mm"))
xl <- "Median CDS footprint density"

c <- s %>% select(median_cds_density_classifiable, model, Sensitivity = sensitivity, Specificity = specificity) %>%
  pivot_longer(c(Sensitivity, Specificity), names_to = "metric", values_to = "pct")
pc <- ggplot(c, aes(median_cds_density_classifiable, pct, colour = model, linetype = metric, shape = metric)) + cut +
  geom_line(linewidth = 0.5) + geom_point(size = 1.4) + lab_pct + scale_colour_manual(values = MODEL_COL) +
  scale_linetype_manual(values = c(Sensitivity = "solid", Specificity = "22")) + scale_shape_manual(values = c(Sensitivity = 16, Specificity = 1)) +
  xs + scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25)) + labs(x = xl, y = "Sensitivity / specificity (%)") + th +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, linetype = "solid")), linetype = guide_legend(order = 2, nrow = 1), shape = guide_legend(order = 2)) +
  theme(legend.box = "vertical", legend.spacing.y = unit(0, "mm"))

p <- pc
f <- file.path(out, "coverage_thinning")
ggsave(paste0(f, ".pdf"), p, width = 3.4, height = 3.4, device = cairo_pdf)
ggsave(paste0(f, ".png"), p, width = 3.4, height = 3.4, dpi = 300)
write.table(s, file.path(out, "coverage_thinning_plot_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(args[1], capture.output(sessionInfo())), file.path(out, "coverage_thinning_sessionInfo.txt"))
