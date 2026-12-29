# expected/ - the paper's numbers (final analysis V06)

One folder per figure. Each `.tsv.gz` file holds the numbers plotted in one panel of the paper (and the statistics
behind it), exactly as written by the production pipeline for the accepted figure
(`results/versions/V06_unique_without_Chen/figures/individual_panels/<Figure>/` in the working project).
The notebooks compare what you compute with these files (`check_table()`); you never need to open them by hand,
but you can (`read.delim("expected/Figure2/fig2A_data.tsv.gz")`).

They are also the starting point of a "level 1" reproduction (redrawing a panel without recomputing it).
