# The numbers of the paper

One folder per figure. Each `.tsv.gz` file holds the numbers shown in one panel of the paper, with the statistics. The notebooks compare
your results with these files. You do not need to open them, but you can, for example in R:

```r
read.delim("expected/Figure2/fig2A_data.tsv.gz")
```
