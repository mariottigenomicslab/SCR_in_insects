#!/usr/bin/env python
"""C15 extra - consensus structure of one alignment window (RNAalifold), parameterised.

Faithful, parameterised version of
~/PycharmProjects/RNAalifold/generate_structure_based_on_coordinates_in_maf_file.py,
which had the gene, the window and all paths hard-coded (FBgn0033712, 790-883) and
wrote into a fixed folder. This version takes them as arguments and writes only
where it is told.

What it does: slices a window out of a per-gene multiple alignment (FASTA, one
record per species, dm6 included), trims columns that are all gaps, writes the
slice as CLUSTAL, and runs RNAalifold to fold the alignment into one consensus
secondary structure for that window.

Faithfully kept quirk (D5 in docs/analyses/C15_rna_structures.md): the window
coordinates are shifted by -3 before being mapped into the alignment
(position_in_ali(start - 3) .. position_in_ali(end - 3)); the reason for the
3-nt shift is not recorded, so it is reproduced, not corrected.

Needs the conda interpreter that provides pyaln, e.g.
  python3 rnaalifold_window.py --help
Writes <out-dir>/window_<start>_<end>_ali.{clustal,alifold,stk} plus RNAalifold's
own alirna.ps/alidot.ps in <out-dir>. Seconds per window.
"""
import argparse
import os
import subprocess
import sys

from pyaln import Alignment


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--alignment", required=True,
                   help="per-gene alignment in FASTA (original: from_maf_to_fasta/<gene>.fasta, "
                        "or <gene>.rev.fasta for genes on the minus strand)")
    p.add_argument("--start", type=int, required=True, help="window start in transcript coordinates")
    p.add_argument("--end", type=int, required=True, help="window end in transcript coordinates")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--reference", default="dm6", help="sequence whose coordinates --start/--end use")
    p.add_argument("--rnaalifold", default="RNAalifold")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--offset", type=int, default=3,
                   help="coordinate shift kept from the original script (default 3; 0 disables it)")
    args = p.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    with open(args.alignment) as fh:
        ali = Alignment(fh, fileformat="fasta")

    start_col = ali.position_in_ali(args.reference, args.start - args.offset)
    end_col = ali.position_in_ali(args.reference, args.end - args.offset)
    window = ali[:, [(start_col, end_col)]].trim_gaps(1)

    tag = "window_%d_%d_ali" % (args.start, args.end)
    clustal = os.path.join(args.out_dir, tag + ".clustal")
    window.write("clustal", to_file=clustal)

    out = os.path.join(args.out_dir, tag + ".alifold")
    # The original ran ViennaRNA 2.5.1 (/software/ViennaRNA-2.5.1/src/bin/RNAalifold). The conda
    # builds available here are 2.3.3, which understand neither --jobs nor --aln-stk, so both flags
    # are passed only when the binary supports them: the consensus structure is still computed, but
    # the energy model is that of 2.3.3, not 2.5.1 (D6).
    help_text = subprocess.run([args.rnaalifold, "--help"], stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT).stdout.decode("utf-8", "replace")
    cmd = [args.rnaalifold]
    if "--jobs" in help_text:
        cmd.append("--jobs=%d" % args.jobs)
    else:
        print("note: %s does not support --jobs, running single-threaded" % args.rnaalifold)
    if "--aln-stk" in help_text:
        cmd.append("--aln-stk=" + tag)          # Stockholm copy of the alignment, as the original asked for
    else:
        print("note: %s does not support --aln-stk, no Stockholm file will be written" % args.rnaalifold)
    cmd.append(os.path.abspath(clustal))   # RNAalifold runs with cwd=out_dir so its .ps files land there
    print("running: %s > %s" % (" ".join(cmd), out))
    with open(out, "w") as fh:
        # RNAalifold writes its PostScript next to the working directory
        rc = subprocess.call(cmd, stdout=fh, cwd=args.out_dir)
    if rc != 0:
        sys.exit("RNAalifold failed with exit code %d" % rc)
    print(open(out).read().rstrip())
    print("wrote %s and %s" % (clustal, out))


if __name__ == "__main__":
    main()
