# Conservation across 23 fly species

**What this does.** For each gene it reads an alignment of the same region in 23 *Drosophila* species and measures how well the
sequence is conserved: identity of the nucleotides and of the protein, identity of the stop codon itself, conservation of the
third codon position, and the identity at each position 100 nucleotides before and after the stop codon.

**Why.** A readthrough extension that is kept unchanged during evolution is probably useful to the fly. Four parts of the
readthrough score and panels I and J of Figure 2 come from these numbers. The result tables are in the downloaded data
(`info_about_positions_main.tsv` and `info_about_positions_second.tsv`), so you do not need to run this step.

## How it works

Columns where the *D. melanogaster* sequence has a gap are removed. A codon counts only if at least 70 % of the species have a
complete codon there.

## How to run it

**You need** Python 3 with numpy, pandas, biopython and [pyaln](https://github.com/marco-mariotti/pyaln), and one folder of
alignments per region (one FASTA file per gene, named after the gene).

```bash
python3 -I conservation_from_alignments.py \
  --main-dir <alignments of the canonical CDS> \
  --second-dir <alignments of the readthrough extension> \
  --out-dir my_conservation --regions main,second --workers 8
```

`python3 conservation_from_alignments.py --help` shows all options, among them `--utr3-dir` for the 3'UTR (used in Figure 2).

## What you also need

**The alignments are not included.** They were cut out of the whole-genome alignment of 27 species
([UCSC multiz27way, dm6](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/)), one file per gene and region. The script
that cuts them is not available, so this step cannot be repeated from the release alone.
