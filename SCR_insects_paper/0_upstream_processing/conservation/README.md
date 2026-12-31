# Conservation across 23 fly species

**What this does.** For each gene it reads an alignment of the same region in 23 *Drosophila* species and measures how well the
sequence is conserved: identity of the nucleotides and of the protein, identity of the stop codon itself, conservation of the
third codon position, and the identity at each position 100 nucleotides before and after the stop codon.

**Why.** A readthrough extension that is kept unchanged during evolution is probably useful to the fly. Four parts of the
readthrough score and panels F and G of Figure 2 come from these numbers. The result tables are in the downloaded data
(`info_about_positions_main.tsv` and `info_about_positions_second.tsv`), so you do not need to run this step.

## How it works

Columns where the *D. melanogaster* sequence has a gap are removed. A codon counts only if at least 70 % of the species have a
complete codon there.

## How to run it

**1. Get the alignments.** Follow [`alignments/`](../alignments/README.md): it installs the programs, downloads the alignment from UCSC and
cuts out one file per gene. The small test there includes this step.

**2. Compute the conservation.** Type this in the folder `0_upstream_processing/`:

```bash
python3 conservation/conservation_from_alignments.py \
  --main-dir my_alignments/main --second-dir my_alignments/extension \
  --out-dir my_conservation --summary-gaps n --workers 4
```

`--summary-gaps n` gives the tables of the readthrough score. `--summary-gaps y` gives those of Figure 2I and J: there, a gap counts as a
difference. For all genes, one run took the authors about 50 minutes with 5 processor cores; chromosome 4 takes less than a minute.

**Did it work?** `my_conservation/` contains `info_about_positions_main.tsv` and `info_about_positions_second.tsv`, with one line per gene.

`--help` shows all options, among them `--utr3-dir` for the 3'UTR (used in Figure 2). `get_alignments.py` does not cut out the 3'UTR.

## What was tested

From the authors' own alignments, the published tables are reproduced exactly for all genes. From the UCSC download, they are
reproduced for chromosome 4: see [`alignments/`](../alignments/README.md#what-was-tested).
