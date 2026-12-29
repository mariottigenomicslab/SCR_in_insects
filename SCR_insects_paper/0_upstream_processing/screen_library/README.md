# The reporter screen: design of the library and counting of the reads

**What the screen is.** Pieces of fly genes, 129 nucleotides long and centred on the stop codon, were put into a reporter
construct and tested all together in cells. If a piece makes the cells read through its stop codon, the cells fluoresce more and
end up in a brighter sorted fraction. Sequencing then counts how often each piece appears in each fraction.

This folder holds the two steps that come before the analysis: **designing the pieces** and **counting the reads**. Step 5 of the
pipeline starts from the counts, which are included (`1_input_data/metadata/T9_inputs.tsv.gz`), so you do not need to run
either step.

## Designing the library

Elements were taken from the region around the stop codon, in *D. melanogaster* and in other fly species, together with variants
and control sequences. Restriction sites that would break the cloning were avoided. The library has 10,029 inserts.

| Script | What it adds |
|---|---|
| `library_design/1_elements_with_structure.py` | elements around the stop codon that carry a conserved RNA structure |
| `library_design/2_elements_around_stop.py` | elements around the stop codon without a structure |
| `library_design/3_negative_controls.py` | control elements: the stop codon is replaced by TAAA, which shifts the frame |
| `library_design/4_final_check.py` | checks the finished library |
| `library_design/5_library_table.py` | writes one table with all inserts |

```bash
SCR_LIBRARY_DATA=<folder with the input files> python3 library_design/1_elements_with_structure.py
```

These are the authors' original scripts. **Only the folder of the input files was changed**: it used to be a fixed path and is
now the folder `SCR_LIBRARY_DATA`. The scripts need the alignments of the fly species, the RNAz results and several gene lists,
which are not part of this release, so they are here as a record of what was done rather than as something you can rerun.

## Counting the reads

```bash
FASTQ_DIR=<reads> DESIGN=<design table> BARCODES=<insert sequences> bash run_dimsum.sh
```

[DiMSum](https://github.com/lehner-lab/DiMSum) 1.3 joins the two reads of each pair, finds which insert they come from and
counts them, per sample. The settings of the paper are in the script: the two adapters, a minimum length of 90 nucleotides, an
overlap of at least 10 nucleotides and a minimum base quality of 10.

**The sequencing reads are not included yet.** They will be in the European Nucleotide Archive, study PRJEB132931. The design
table and the list of insert sequences are not part of this release either.

## What happens next

Step 5 of the pipeline keeps the inserts with enough reads (1,095 elements from 683 genes), compares the sorted fractions with a
statistical model, and calls an element active when the result is significant in both replicates. See
[`5_experiments/`](../../5_experiments/README.md).
