# Boosting figure (main Figure 6), panel A: Rluc stop/sense ratio of every well (the test is in 16_figure_boosting.R).
# Sourced by 16_figure_boosting.R with T12 and STATS set; alone: Rscript --vanilla 14_boost_panelA_wells.R <T12_luciferase.tsv> <stats_dir>
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(grid) })
if (!exists("T12") || !exists("STATS")) { a14 <- commandArgs(TRUE); stopifnot(length(a14) == 2); T12 <- a14[1]; STATS <- a14[2] }
st <- STATS; dir.create(st, showWarnings = FALSE, recursive = TRUE)
L <- read.delim(T12) %>%
  mutate(g = toupper(symbol), g = ifelse(grepl("^NACHR", g), "NACHRALPHA1", ifelse(grepl("INSERT", g), "NO_INSERT", g)))
K <- L %>% filter((cells == "S2" & experiment %in% 8:9) | (cells == "HEK293" & experiment %in% 4:6),
                  g %in% c("ADGF-A", "BI", "DARK", "NACHRALPHA1", "YEM", "NO_INSERT"))
sense <- K %>% filter(stop_codon %in% c("CGA", "CAG")) %>% group_by(cells, g, experiment) %>% summarise(s = mean(Rluc), .groups = "drop")
W <- K %>% filter(stop_codon %in% c("TGA", "TAG", "TAA", "TAAA")) %>% inner_join(sense, by = c("cells", "g", "experiment")) %>%
  mutate(ratio = Rluc / s, cat = factor(ifelse(stop_codon == "TAAA", "FS", "stop"), c("stop", "FS")),
         codon = factor(c(TAA = "UAA", TAAA = "FS", TAG = "UAG", TGA = "UGA")[stop_codon], c("UAA", "FS", "UAG", "UGA")),
         cells = factor(cells, c("HEK293", "S2")), pair = paste(g, ATG_mutated))
G <- filter(W, g != "NO_INSERT"); NI <- filter(W, g == "NO_INSERT")
write.table(W %>% select(cells, g, condition_pair = pair, cat, stop_codon, experiment, Rluc, ratio),
            file.path(st, "panelA_wells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cols <- c(UAA = "#5a388d", FS = "#c22b08", UAG = "#f98015", UGA = "#2177b3")
