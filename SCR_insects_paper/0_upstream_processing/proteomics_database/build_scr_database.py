#!/usr/bin/env python3
"""Build the protein database for the search of stop codon readthrough peptides (Figure 4).

  step 1  translate the main ORF plus the readthrough extension of each transcript; the stop codon
          between them is written as X
  step 2  replace X by each of the 20 amino acids (20 versions of each protein); add contaminant proteins
  step 3  add reversed decoy sequences (needs the program Philosopher)
  step 4  write a table with the position of the stop codon in each target and decoy protein (needs step 3)

Example, from the main folder of this step (see README.md):
  python3 build_scr_database.py --step1-fasta main_orf_and_extension_proteins.fasta.gz --outdir my_database

Rules
  * Step 1 input: one line per transcript: "<transcript_id>_second_orf" <TAB> nucleotide sequence of the main ORF
    (with its stop codon) and the extension, up to and including the next stop codon in frame.
  * Kept: sequences with a length that is a multiple of 3 and exactly two stop codons. Others go to
    <prefix>_excluded_no_second_stop.fasta and are not searched. Identical sequences are kept once.
  * Name of a protein: <transcript>__<gene_id>__<symbol>__stopindex_<position of X, from 1>__SCR (or __notSCR).
    SCR = the transcript is in the list of readthrough candidates.
  * Name after step 2: the same, with _<position of X, from 0>_<amino acid> added.
"""
import argparse
import glob
import gzip
import os
import subprocess
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

STANDARD_20 = "ACDEFGHIKLMNPQRSTVWY"   # used for the paper


def read_fasta(path):
    """Read a FASTA file, compressed (.gz) or not."""
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        return list(SeqIO.parse(fh, "fasta"))


def strip_id(raw_id, suffix):
    # strip() removes a set of letters from both ends; for FlyBase IDs (FBtr + digits) this removes the suffix
    return raw_id.strip(suffix)


def step1_main_extension(table, gene_table, scr_list, out_fa, out_excluded, suffix):
    genes = pd.read_csv(gene_table, sep="\t")
    with open(scr_list) as fh:
        selected = {line.split()[0].strip("'") for line in fh if line.strip()}
    seen = {}
    n_kept = n_excl = n_dup = n_not3 = 0

    def label(tid, x_index):
        row = genes[genes.transcript_id == tid].iloc[0]
        tag = "SCR" if tid in selected else "notSCR"
        return f"{tid}__{row.gene_ID}__{row.symbol}__stopindex_{x_index + 1}__{tag}"

    with open(table) as fin, open(out_fa, "w") as fa, open(out_excluded, "w") as ex:
        for line in fin:
            if not line.strip():
                continue
            fields = line.split()
            tid = strip_id(fields[0], suffix)
            nt = Seq(fields[1].strip("\n"))
            if len(nt) % 3 != 0:
                n_not3 += 1
                continue
            aa = nt.translate(stop_symbol="X")
            xs = [i for i, c in enumerate(str(aa)) if c == "X"]
            if len(xs) == 2:
                if nt in seen:
                    n_dup += 1
                    continue
                seen[nt] = tid
                rec = SeqRecord(aa[:-1], id=label(tid, xs[0]), description="")
                SeqIO.write(rec, fa, "fasta")
                n_kept += 1
            else:
                rec = SeqRecord(aa, id=label(tid, xs[0]), description="")
                SeqIO.write(rec, ex, "fasta")
                n_excl += 1
    print(f"step1: kept {n_kept}; excluded (not 2 stops) {n_excl}; "
          f"duplicate nt sequence {n_dup}; length not multiple of 3 {n_not3}", flush=True)


def make_scr_records(rec, amino_acids):
    s = str(rec.seq)
    pos = s.find("X")
    if pos == -1:
        raise ValueError(f"No X found in {rec.description}")
    return [SeqRecord(Seq(s.replace("X", a)), id=f"{rec.id}_{pos}_{a}", name="", description="")
            for a in amino_acids]


def step2_substitute(in_fa, contams_fa, out_replaced, out_replaced_contams, amino_acids):
    db = [SeqRecord(Seq(str(r.seq).upper()), id=r.id, name=r.name, description=r.description)
          for r in read_fasta(in_fa)]
    replaced = [r for rec in db for r in make_scr_records(rec, amino_acids)]
    if len(replaced) != len(db) * len(amino_acids):
        sys.exit("step2: record count check failed")
    SeqIO.write(replaced, out_replaced, "fasta")
    if not contams_fa:
        print(f"step2: {len(db)} proteins x {len(amino_acids)} aa = {len(replaced)}; no contaminants added", flush=True)
        return db
    contams = read_fasta(contams_fa)
    SeqIO.write(replaced + contams, out_replaced_contams, "fasta")
    print(f"step2: {len(db)} proteins x {len(amino_acids)} aa = {len(replaced)}; "
          f"+ {len(contams)} contaminants", flush=True)
    return db


def step3_decoys(philosopher, fasta, workdir):
    # philosopher writes <YYYY-MM-DD>-decoys-<basename>.fas next to the input
    subprocess.run([philosopher, "workspace", "--init"], check=True, cwd=workdir)
    subprocess.run([philosopher, "database", "--custom", os.path.abspath(fasta)], check=True, cwd=workdir)
    subprocess.run([philosopher, "workspace", "--clean"], check=False, cwd=workdir)
    hits = sorted(glob.glob(os.path.join(workdir, f"*-decoys-{os.path.basename(fasta)}.fas")))
    if not hits:
        sys.exit(f"step3: no philosopher output found for {fasta}")
    return hits[-1]


def step4_lookup(targets, decoy_fas, out_csv):
    target_ids = {r.id for r in targets}
    recs = list(SeqIO.parse(decoy_fas, "fasta"))
    lk = pd.DataFrame(index=[r.id for r in recs])
    lk["Stop"] = [str(r.seq).find("X") for r in recs]
    lk["Type"] = ["Target" if r.id in target_ids else "Decoy" for r in recs]
    lk["SCR_Annotated"] = [i.split("__")[-1] == "SCR" for i in lk.index]
    lk.to_csv(out_csv)
    print(f"step4: lookup rows {len(lk)} ({(lk.Type == 'Decoy').sum()} decoys)", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--step1-fasta", help="start from the result of step 1 (FASTA, may be .gz)")
    p.add_argument("--main-second-table", help="TSV: transcript_id, nt sequence main ORF + extension")
    p.add_argument("--transcript-gene-table", help="TSV with columns transcript_id, gene_ID, symbol")
    p.add_argument("--scr-transcripts", help="SCR candidate transcript IDs, first column")
    p.add_argument("--contaminants", help="FASTA file of contaminant proteins (see README.md)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", default="main_orf_second_orf_sequence_protein")
    p.add_argument("--id-suffix", default="_second_orf", help="ending removed from the transcript IDs of step 1")
    p.add_argument("--amino-acids", default=STANDARD_20,
                   help="amino acids put at the stop codon (default: the 20 standard ones)")
    p.add_argument("--philosopher", help="path of the program Philosopher; without it steps 3 and 4 are skipped")
    a = p.parse_args()

    if a.philosopher and not a.contaminants:
        sys.exit("--philosopher also needs --contaminants")
    os.makedirs(a.outdir, exist_ok=True)
    o = lambda name: os.path.join(a.outdir, name)
    base = o(f"{a.prefix}.fasta")
    for f in (base, o(f"{a.prefix}_replaced.fasta")):
        if os.path.exists(f):
            sys.exit(f"refusing to overwrite {f}; use a new --outdir")

    if a.step1_fasta:
        base = a.step1_fasta
    elif a.main_second_table and a.transcript_gene_table and a.scr_transcripts:
        step1_main_extension(a.main_second_table, a.transcript_gene_table, a.scr_transcripts,
                             base, o(f"{a.prefix}_excluded_no_second_stop.fasta"), a.id_suffix)
    else:
        sys.exit("give --step1-fasta, or all of --main-second-table, --transcript-gene-table, --scr-transcripts")
    targets = step2_substitute(base, a.contaminants, o(f"{a.prefix}_replaced.fasta"),
                               o(f"{a.prefix}_replaced_contams.fasta"), a.amino_acids)
    if a.philosopher:
        if base.endswith(".gz"):          # Philosopher reads an unpacked file
            plain = o(f"{a.prefix}.fasta")
            with gzip.open(base, "rt") as fi, open(plain, "w") as fo:
                fo.write(fi.read())
            base = plain
        search_db = step3_decoys(a.philosopher, o(f"{a.prefix}_replaced_contams.fasta"), a.outdir)
        lookup_db = step3_decoys(a.philosopher, base, a.outdir)
        step4_lookup(targets, lookup_db, o("SCR_protein_and_decoy_lookup.csv"))
        print(f"database for the search: {search_db}\ntable of stop positions: "
              f"{o('SCR_protein_and_decoy_lookup.csv')}", flush=True)


if __name__ == "__main__":
    main()
