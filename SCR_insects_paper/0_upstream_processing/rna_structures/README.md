# Conserved RNA structures (RNAz)

**What this does.** A stop codon is read through more often when the mRNA folds into a stable structure just after it: the
structure slows the ribosome down. A structure that matters is usually kept during evolution, even while the sequence changes.
RNAz finds exactly that: for each window of an alignment of several species it asks whether the RNA is more stable than random
sequence, and whether the differences between species preserve the fold.

The screen slides a window of 120 nucleotides along each gene, in steps of 20, and scores every window. Overlapping positive
windows are joined into one locus.

**Why.** Panels K and L of Figure 2, and the design of the reporter library. The result tables are in the downloaded data, so
you do not need to run this step.

## How to run it

**You need** the [RNAz 2.x](https://www.tbi.univie.ac.at/~wash/RNAz/) programs and ViennaRNA, and one alignment file per gene.
The authors used RNAz 2.1.1 and ViennaRNA 2.5.1. It takes about 45 seconds of processor time per gene (about 7 hours for all
13,000 genes with 24 jobs at a time).

```bash
bash rnaz_screen.sh --maf-dir <alignments> --out my_screen --jobs 4
python3 -I rnaz_summary.py --mode windows --rnaz-dir my_screen/rnaz \
  --transcript-gtf <transcripts.gtf> --out-prefix my_screen/windows
```

**To test that the programs work**, without any data of this project (a few seconds):

```bash
bash smoke_test.sh
```

It builds a small artificial alignment with a known hairpin and checks that RNAz finds it.

## Two things to know

- **The screen gives slightly different results each time.** The step that picks a sample of species draws at random and
  cannot be given a fixed starting value. Repeating the screen for 80 genes nevertheless gave exactly the same calls as the
  published run (correlation 1.0000; no window changed class).
- **Two thresholds.** The screen keeps every window with a probability above 0.5. Figure 2 then counts only structures above
  0.8.

## Files

| File | Content |
|---|---|
| `rnaz_screen.sh` | the screen; `--help` shows all options |
| `rnaz_summary.py` | turns the output into one table of windows or loci |
| `rnaalifold_window.py` | the consensus structure of a single window (RNAalifold) |
| `smoke_test.sh` | the test described above |

## What you also need

**The alignments are not included.** They come from the whole-genome alignment of 27 species
([UCSC multiz27way, dm6](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/multiz27way/)), cut per gene. Preparing them included
steps done by hand (a few genes were repaired or left out), so this part is not scripted.
