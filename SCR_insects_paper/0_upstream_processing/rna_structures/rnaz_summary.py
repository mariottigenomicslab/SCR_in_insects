#!/usr/bin/env python3
"""C15 step 2/2 - turn the per-gene RNAz output into the two summary GTFs (bioRxiv v1, faithful).

The published figures use two different summary files, produced by two different
parsers of the same RNAz run (route maf_fasta_maf, replicate rep1):

  loci     clustered, filtered loci: one line per locus that passed
           rnazCluster.pl | rnazFilter.pl "P>0.5" | rnazIndex.pl --gff -w -l.
           Reference: RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_only_locus.gtf
           (17,872 loci in 7,960 genes).
           Faithful to ~/scripts/parse_RNAz_gff_files_maf_fasta_maf.py +
           edit_RNAz_summary_lmaf_fasta_maf.py + the two awk steps and the
           `grep 'locus_id l'` recorded in ~/scripts/RNAz_pipeline (steps 11-12, 14).

  windows  every window RNAz reported, parsed straight out of the raw .rnaz files, with
           no clustering and no further filter (RNAz's own --cutoff=0.5 already suppresses
           windows below P = 0.5, so the file starts at 0.500003).
           Reference: RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf
           (58,349 windows). This is the file Fig. 2K/2L use, applying P > 0.8 in R.
           Faithful to ~/scripts/custom_parser_RNAz.py +
           edit_RNAz_summary_lmaf_fasta_maf_custom.py.

Two faithfully reproduced quirks of the original code are kept (see
docs/analyses/C15_rna_structures.md, discrepancies D3 and D4):
  * windows mode: the end coordinate is computed as start + length + 2 (1-based),
    i.e. 2 nt beyond the window;
  * windows mode: the strand is forced to "+" for every gene, while loci mode
    takes the strand of the transcript.

Reads   : --gff-dir or --rnaz-dir (output of c15_rnaz_screen.sh), --transcript-gtf
Writes  : <out-prefix>_summary.raw (intermediate, as the original kept it) and
          <out-prefix>.gtf; in loci mode also <out-prefix>_only_locus.gtf
Needs   : nothing but the standard library; seconds to a few minutes, little memory.
"""
import argparse
import os
import re
import sys

BANNER = re.compile(r"#{4,}\s+RNAz\s+\S+\s+#{4,}")   # version-tolerant: original hard-coded "RNAz 2.1.1"
PROB = " SVM RNA-class probability: "


def transcript_maps(gtf):
    """gene_id -> (chromosome, transcript_id, strand), as the original dictionaries.

    Like the original scripts, a later line for the same gene overwrites an earlier one.
    """
    chrom, tx, strand = {}, {}, {}
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 9:
                continue
            attrs = f[8].split(" ")
            gene = attrs[1].strip(';').strip('"').strip()
            gene = gene.strip('"')
            transcript = attrs[3].strip(";\n").strip('"') if len(attrs) > 3 else ""
            chrom[gene] = f[0]
            tx[gene] = transcript
            strand[gene] = f[6]
    return chrom, tx, strand


def gtf_line(gene, start, end, strand, score, feature_id, source="RNAz", feature="structuredRNA",
             transcript=""):
    """The final one-line format of both reference GTFs (column 1 is the gene id)."""
    attrs = "gene_id %s; transcript_id %s; RNAz_p_score %s; locus_id %s;" % (
        gene, transcript, score, feature_id)
    return "\t".join([gene, source, feature, str(start), str(end), ".", strand, ".", attrs]) + "\n"


def run_loci(args, chrom, tx, strand):
    """Per-gene rnazIndex GFF -> raw summary -> final GTF (+ loci-only GTF)."""
    raw_path = args.out_prefix + "_summary.raw"
    missing, n_raw = set(), 0
    with open(raw_path, "w") as raw:
        for name in sorted(os.listdir(args.gff_dir)):
            if not name.endswith(".gff"):
                continue
            gene = name[:-4]
            if gene not in chrom:
                missing.add(gene)
                continue
            with open(os.path.join(args.gff_dir, name)) as fh:
                for line in fh:
                    if not line.strip() or line.startswith("#"):
                        continue
                    # original: line.replace("dm6", "dm6." + chromosome) then append the gene id
                    raw.write(line.rstrip("\n").replace("dm6", "dm6." + chrom[gene]) + "\t" + gene + "\n")
                    n_raw += 1

    n_out = n_loci = 0
    with open(raw_path) as raw, open(args.out_prefix + ".gtf", "w") as out, \
            open(args.out_prefix + "_only_locus.gtf", "w") as only:
        for line in raw:
            f = line.rstrip("\n").split("\t")
            gene = f[-1]
            source, feature, start, end = f[1], f[2], f[3], f[4]
            score = f[5]
            attrs = f[7] if len(f) > 8 else f[-2]      # rnazIndex puts the id in the last GFF field
            parts = attrs.split()
            feature_id = parts[1].strip('"') if len(parts) > 1 else attrs.strip('"')
            row = gtf_line(gene, start, end, strand[gene], score, feature_id,
                           source=source, feature=feature, transcript=tx[gene])
            out.write(row)
            n_out += 1
            if "locus_id l" in row:                    # original: grep 'locus_id l'
                only.write(row)
                n_loci += 1
    if missing:
        print("genes absent from the transcript GTF (skipped, as the original did): %d" % len(missing),
              file=sys.stderr)
    print("loci mode: %d GFF lines -> %d GTF lines, of which %d loci" % (n_raw, n_out, n_loci))


def run_windows(args, chrom, tx, strand):
    """Raw .rnaz files -> every reported window, no clustering, no filter beyond RNAz --cutoff."""
    raw_path = args.out_prefix + "_summary.raw"
    n_win, missing = 0, set()
    with open(raw_path, "w") as raw:
        for name in sorted(os.listdir(args.rnaz_dir)):
            if not name.endswith(".rnaz"):
                continue
            gene = name[:-5]
            if gene not in chrom:
                missing.add(gene)
                continue
            n, prob = 0, None
            with open(os.path.join(args.rnaz_dir, name)) as fh:
                for line in fh:
                    if BANNER.search(line):            # a new window record starts
                        n += 1
                    elif PROB in line:
                        prob = line.split()[3].strip("\n")
                    elif line.startswith(">dm6"):
                        f = line.split()
                        start = int(f[1]) + 1
                        stop = start + int(f[2]) + 1   # faithful: 2 nt beyond the window (D4)
                        raw.write("\t".join(["dm6." + chrom[gene], "RNAz", "structuredRNA",
                                             str(start), str(stop), prob, "+",
                                             "id window%d" % n, gene]) + "\n")
                        n_win += 1
    n_out = 0
    with open(raw_path) as raw, open(args.out_prefix + ".gtf", "w") as out:
        for line in raw:
            f = line.rstrip("\n").split("\t")
            gene = f[-1]
            feature_id = f[7].split()[1]
            out.write(gtf_line(gene, f[3], f[4], "+", f[5], feature_id,   # faithful: strand forced "+" (D3)
                               source=f[1], feature=f[2], transcript=tx[gene]))
            n_out += 1
    if missing:
        print("genes absent from the transcript GTF (skipped, as the original did): %d" % len(missing),
              file=sys.stderr)
    print("windows mode: %d windows -> %d GTF lines" % (n_win, n_out))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mode", choices=("loci", "windows"), required=True)
    p.add_argument("--gff-dir", help="<screen out>/gff (mode loci)")
    p.add_argument("--rnaz-dir", help="<screen out>/rnaz (mode windows)")
    p.add_argument("--transcript-gtf", required=True,
                   help="one line per transcript, dm6 coordinates "
                        "(original: Dm6_all_genes_transcript_liftover.gtf)")
    p.add_argument("--out-prefix", required=True)
    args = p.parse_args()
    if args.mode == "loci" and not args.gff_dir:
        p.error("mode loci needs --gff-dir")
    if args.mode == "windows" and not args.rnaz_dir:
        p.error("mode windows needs --rnaz-dir")
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)
    chrom, tx, strand = transcript_maps(args.transcript_gtf)
    print("transcript GTF: %d genes" % len(chrom))
    (run_loci if args.mode == "loci" else run_windows)(args, chrom, tx, strand)


if __name__ == "__main__":
    main()
