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

Install [DiMSum](https://github.com/lehner-lab/DiMSum) 1.3 (Linux) once, in this folder:

```bash
conda env create -f dimsum.yml
```

DiMSum also needs two programs in the right version. The file `dimsum.yml` installs cutadapt 2.8. For the exact counts of the
paper, add VSEARCH 2.15.2:

```bash
curl -L https://github.com/torognes/vsearch/releases/download/v2.15.2/vsearch-2.15.2-linux-x86_64.tar.gz | tar xz
export PATH=$PWD/vsearch-2.15.2-linux-x86_64/bin:$PATH      # after "conda activate dimsum", in every new terminal
```

| cutadapt | VSEARCH | Reads counted in `ultralow01` | Inserts with the same count as in the paper |
|---|---|---|---|
| 2.8 | 2.15.2 | 3,779,522 | all 9,937 |
| 2.8 | 2.17 or newer | 3,849,275 | 97.9 % |
| 2.4 (comes with the conda package of DiMSum 1.3) | 2.17 or newer | 2,970,165 | 11.6 % |

- **cutadapt before 2.5** ignores the allowed error rate for these adapters (0.1 is used instead of 0.2), so reads with small
  sequencing errors in the adapter are lost. `run_dimsum.sh` stops if it finds such a version.
- **VSEARCH 2.15.2 is the version that gives the exact counts of the paper.** From 2.17 on, VSEARCH joins more read pairs for
  about 2 % of the inserts, mostly inserts with repeats, so those inserts end up with higher counts.

Download the reads (see below), then start the counting:

```bash
conda activate dimsum
FASTQ_DIR=<folder with the unpacked reads> bash run_dimsum.sh
```

**Memory:** DiMSum needs 5-6 GB per core. The script uses 3 cores (about 15 GB; 70 minutes for all samples). With more memory,
write for example `NUM_CORES=8` before the command. If memory runs out, DiMSum stops with `Error in unserialize(node$con)`.

**Trying it with a few samples:** keep the line `Unsorted02` in your design table. It is the input sample, and DiMSum does not run
without one.

DiMSum joins the two reads of each pair, finds which insert they come from and
counts them, per sample. The settings of the paper are in the script: the two adapters, a minimum length of 90 nucleotides, an
overlap of at least 10 nucleotides and a minimum base quality of 10.

The counting and the analysis of the screen follow the approach of
[Toledano et al. 2024](https://doi.org/10.1038/s41588-024-01878-5).

**The sequencing reads** are in the European Nucleotide Archive, study
[PRJEB132931](https://www.ebi.ac.uk/ena/browser/view/PRJEB132931) (19 GB). To download and unpack them into the folder `reads/`:

```bash
mkdir -p reads
for run in $(seq 18399508 18399517); do
  for pair in 1 2; do
    file=ERR${run}_$pair.fastq.gz
    curl -f --retry 10 -o reads/$file https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR183/0${run: -2}/ERR$run/$file && gunzip reads/$file
  done
done
```

| Fraction | Replicate 1 | Replicate 2 |
|---|---|---|
| ultralow | ERR18399508 | ERR18399512 |
| low | ERR18399509 | ERR18399513 |
| medium | ERR18399510 | ERR18399514 |
| high | ERR18399511 | ERR18399515 |
| unsorted | ERR18399516 | ERR18399517 |

These reads still contain the adapters, so the script starts at stage 1 of DiMSum; stage 2 removes the adapters. If your reads
are already trimmed by DiMSum, write `START_STAGE=3` before the command.

**What was tested:** with the settings of the script and the versions above, all 10 samples give the published count for every one
of the 9,937 inserts in the table of counts, with no insert missing and none extra. This was checked twice: first with the trimming
and joining commands of DiMSum run directly on the complete public read files, and then (31 December, on a second computer: Ubuntu
26.04, 16 cores, 30 GB of memory) with a **complete DiMSum 1.3 run, stages 1 to 5**, using the unmodified `run_dimsum.sh`, the
environment installed from `dimsum.yml` (cutadapt 2.8), VSEARCH 2.15.2 and 3 cores; it took 60 minutes. DiMSum was also run on all 10
samples with cutadapt 2.4 and a newer VSEARCH; it finished, with the lower counts shown in the table. For the environment, conda finds
a compatible set of programs, and `pip` replaces cutadapt 2.4 by 2.8.

**A message you can ignore:** the log can show `There were problems while running 'dimsum__diagnostics_report'`. The run still
finishes and the counts are identical. The cause was not investigated.

**The two other input files are in this folder:**

- `design_table.tsv`: which read files belong to which sample. The samples have the same names as in the table of counts
  (`ultralow01` = fraction ultralow, replicate 1);
- `insert_sequences.tsv.gz`: the sequences of the 10,029 inserts, which DiMSum looks for. Two inserts are left out: they contain
  unknown bases (N) and cannot be counted.

## What happens next

Step 5 of the pipeline keeps the inserts with enough reads (1,095 elements from 683 genes), compares the sorted fractions with a
statistical model, and calls an element active when the result is significant in both replicates. See
[`5_experiments/`](../../5_experiments/README.md).
