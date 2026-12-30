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

**1. Get the alignments.** Follow [`alignments/`](../alignments/README.md): it installs the programs (RNAz 2.1.1 and ViennaRNA), downloads
the alignment from UCSC and cuts out one file per gene.

**2. Run the screen.** Type this in the folder `0_upstream_processing/`:

```bash
bash rna_structures/rnaz_screen.sh --maf-dir my_alignments/mrna_maf --out my_screen --jobs 4
python3 rna_structures/rnaz_summary.py --mode windows --rnaz-dir my_screen/rnaz \
  --transcript-gtf my_alignments/mrna_dm6.gtf --out-prefix my_screen/windows
```

It takes about 45 seconds of processor time per gene (about 7 hours for all 13,000 genes with 24 jobs at a time). Add `--limit 10` to
the first command to try ten genes. The result is `my_screen/windows.gtf`.

**To test it on real genes**, type `bash test_step0.sh`. `smoke_test.sh` is a second test, with an artificial hairpin.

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
| `smoke_test.sh` | the test with an artificial hairpin |

## Difference from the published screen

The authors repaired or left out a few genes by hand. That part is not scripted, so these genes can differ.
