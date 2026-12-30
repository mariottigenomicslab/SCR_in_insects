#!/usr/bin/env python3
"""Estimate how many identified readthrough peptides are false, with entrapment ("twin") sequences.

A twin is a copy of a protein in which only the readthrough extension is shuffled. Twins do not exist in the
fly, so every twin peptide accepted by the search is a known false identification.

  command "twins"  make one twin per protein, and measure r = searchable twin peptides / searchable real peptides
  command "fdp"    false discovery proportion after the search: FDP = N_E * (1 + 1/r) / (N_T + N_E)
                   N_T, N_E = accepted real and twin identifications (combined estimator, Wen et al. 2025,
                   Nat Methods 22:1454)

Between the two commands: add the amino acids at the stop codon and the decoys (build_scr_database.py), search
the spectra, and filter at 1% FDR. This script does not do the search or the filtering.

Examples
  python3 entrapment_fdp.py twins --fasta main_orf_and_extension_proteins.fasta.gz --controls ultrastop_ids.txt \\
      --out-fasta proteins_and_twins.fasta --out-ratio ratio.tsv
  python3 build_scr_database.py --step1-fasta proteins_and_twins.fasta --outdir my_database
  python3 entrapment_fdp.py fdp --table accepted_peptides.tsv --ratio 0.857
  python3 entrapment_fdp.py fdp --counts 101 2 --ratio 0.857

Rules
  * Input: protein sequences with one X at the stop codon, followed by the extension.
  * Only the extension is shuffled, and only between two cleavage sites. K, R, P and the last residue stay in
    place, so each twin peptide has the same length, composition and mass as its real partner.
  * Identical extensions get identical twins. The same seed always gives the same twins.
  * A shuffle is repeated (up to 20 times) if a twin peptide equals an existing peptide (I = L), or if fewer than
    4 b/y fragment ions separate it from its partner (20 ppm). The best attempt is kept.
  * No twin: ultrastop controls (--controls), and extensions that shuffling cannot change.
  * Name of a twin: name of the protein + "|entrap".
  * An identification counts as twin only if all proteins it maps to are twins. If it maps to twins and real
    proteins it is ambiguous and is not counted.
  * Amino acids at the stop codon: the 20 standard ones by default, as in build_scr_database.py.
"""
import argparse
import csv
import gzip
import hashlib
import os
import random
import sys

LABEL = "|entrap"
FIXED = set("KRPX*")               # residues that are never moved
MISSED_CLEAVAGES = 2               # digestion: trypsin, cuts after every K and R
MIN_LENGTH, MAX_LENGTH = 7, 50     # peptide length
MIN_MASS, MAX_MASS = 400.0, 5000.0
MAX_ATTEMPTS = 20
MIN_FRAGMENTS = 4
TOLERANCE_PPM = 20.0
WATER, PROTON = 18.0105646863, 1.00727646688
MASS = {"G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841, "T": 101.04768,
        "C": 103.00919, "L": 113.08406, "I": 113.08406, "N": 114.04293, "D": 115.02694, "Q": 128.05858,
        "K": 128.09496, "E": 129.04259, "M": 131.04049, "H": 137.05891, "F": 147.06841, "R": 156.10111,
        "Y": 163.06333, "W": 186.07931, "U": 150.95363, "O": 237.14773}


def read_fasta(path):
    """List of (name, sequence); the file may be compressed (.gz)."""
    records = []
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                records.append([line[1:].split()[0], []])
            elif line:
                records[-1][1].append(line.upper())
    return [(name, "".join(parts)) for name, parts in records]


def scr_peptides(protein, stop):
    """(start, end) of each searchable tryptic peptide that contains the stop position or lies after it."""
    cuts = [0] + [i + 1 for i, aa in enumerate(protein[:-1]) if aa in "KR"] + [len(protein)]
    found = []
    for i, start in enumerate(cuts[:-1]):
        for end in cuts[i + 1:i + 2 + MISSED_CLEAVAGES]:
            if end > stop and MIN_LENGTH <= end - start <= MAX_LENGTH:
                mass = WATER + sum(MASS.get(aa, 0.0) for aa in protein[start:end])
                if MIN_MASS <= mass <= MAX_MASS:
                    found.append((start, end))
    return found


def separating_fragments(peptide, partner):
    """Number of b and y ions with a different mass in two peptides of the same length."""
    total_1, total_2 = (sum(MASS.get(aa, 0.0) for aa in p) for p in (peptide, partner))
    count, b1, b2 = 0, 0.0, 0.0
    for aa1, aa2 in zip(peptide[:-1], partner[:-1]):
        b1 += MASS.get(aa1, 0.0)
        b2 += MASS.get(aa2, 0.0)
        limit = TOLERANCE_PPM * 1e-6
        count += abs(b1 - b2) > (max(b1, b2) + PROTON) * limit
        count += abs(b1 - b2) > (max(total_1 - b1, total_2 - b2) + WATER + PROTON) * limit
    return count


def movable_positions(extension):
    """Groups of positions that may be exchanged: between two cleavage sites, without K, R, P and the last one."""
    groups, group = [], []
    for i, aa in enumerate(extension):
        if aa in "KRX*":
            groups.append(group)
            group = []
        elif aa not in FIXED and i != len(extension) - 1:
            group.append(i)
    return [g for g in groups + [group] if len(g) > 1]


def make_twins(proteins, controls, seed):
    """One twin (name, sequence) for each protein that can have one."""
    same = lambda peptide: peptide.replace("I", "L")       # I and L have the same mass
    existing = {same(seq[s:e]) for _, seq in proteins for s, e in scr_peptides(seq, seq.index("X"))}
    chosen, own_peptides = {}, {}      # per extension: its shuffled form, and the peptides of its twins
    twins, n_control, n_no_shuffle = [], 0, 0

    for name, seq in proteins:
        stop = seq.index("X")
        extension = seq[stop + 1:]
        if not extension:
            n_no_shuffle += 1
            continue
        if name in controls or name.split("__")[0] in controls:
            n_control += 1
            continue
        groups = movable_positions(extension)
        movable = {stop + 1 + i for g in groups for i in g}
        spans = scr_peptides(seq, stop)
        real = {same(seq[s:e]) for s, e in spans}
        changed = [(s, e) for s, e in spans if any(s <= i < e for i in movable)]
        own = own_peptides.setdefault(extension, set())

        if extension not in chosen:
            rng = random.Random(int.from_bytes(
                hashlib.blake2b(f"{seed}:{extension}".encode(), digest_size=8).digest(), "big"))
            best = None
            for _ in range(MAX_ATTEMPTS if groups else 0):
                shuffled = list(extension)
                for group in groups:
                    letters = [extension[i] for i in group]
                    rng.shuffle(letters)
                    for i, aa in zip(group, letters):
                        shuffled[i] = aa
                shuffled = "".join(shuffled)
                if shuffled == extension:
                    continue
                twin = seq[:stop + 1] + shuffled
                peptides = {same(twin[s:e]) for s, e in changed}
                n_equal = len(((peptides & existing) - own) | (peptides & real))
                weakest = min((separating_fragments(twin[s:e], seq[s:e]) for s, e in changed), default=0)
                if best is None or (-n_equal, weakest) > best[0]:
                    best = ((-n_equal, weakest), shuffled)
                if n_equal == 0 and weakest >= MIN_FRAGMENTS:
                    break
            if best is None:
                n_no_shuffle += 1
                continue
            chosen[extension] = best[1]

        twin = seq[:stop + 1] + chosen[extension]
        peptides = {same(twin[s:e]) for s, e in changed}
        existing |= peptides
        own |= peptides
        twins.append((name + LABEL, twin))
    print(f"{len(proteins)} proteins: {len(twins)} twins; no twin: {n_control} controls, "
          f"{n_no_shuffle} with an extension that cannot be shuffled")
    return twins


def measure_ratio(proteins, twins, amino_acids):
    """Number of different searchable peptides of the twins and of the real proteins.

    Counted with each amino acid at the stop codon, as in the searched database. Peptides found in both groups are
    left out. Twin peptides are counted by their real partners, so one real peptide is counted once.
    """
    twin_of = dict(twins)
    real_peptides, partner_of = set(), {}
    for name, seq in proteins:
        stop = seq.index("X")
        twin = twin_of.get(name + LABEL)
        for aa in amino_acids:
            real = seq.replace("X", aa).replace("I", "L")
            spans = scr_peptides(real, stop)
            real_peptides.update(real[s:e] for s, e in spans)
            if twin:
                fake = twin.replace("X", aa).replace("I", "L")
                for s, e in spans:
                    partner_of.setdefault(fake[s:e], real[s:e])
    n_twin = len({partner for peptide, partner in partner_of.items() if peptide not in real_peptides})
    n_real = len(real_peptides - set(partner_of))
    return n_twin, n_real


def count_table(path, column):
    """Accepted real, twin and ambiguous identifications in a table with one row per peptide (or per spectrum)."""
    counts = {"target": 0, "entrapment": 0, "ambiguous": 0}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="," if path.endswith(".csv") else "\t")
        if column not in (reader.fieldnames or []):
            sys.exit(f"no column '{column}' in {path}; use --column")
        for row in reader:
            is_twin = [LABEL in name for name in row[column].split(";") if name.strip()]
            if not is_twin:
                sys.exit(f"empty '{column}' in {path}, line {reader.line_num}")
            counts["entrapment" if all(is_twin) else "ambiguous" if any(is_twin) else "target"] += 1
    return counts


def run_twins(a):
    for path in (a.out_fasta, a.out_ratio):
        if os.path.exists(path):
            sys.exit(f"refusing to overwrite {path}")
    proteins = read_fasta(a.fasta)
    wrong = [name for name, seq in proteins if seq.count("X") != 1]
    if wrong:
        sys.exit(f"{len(wrong)} sequences do not have exactly one X, for example {wrong[0]}")
    if len({name for name, _ in proteins}) != len(proteins):
        sys.exit("protein names are not unique")
    controls = set()
    if a.controls:
        with open(a.controls) as fh:
            controls = {line.split()[0] for line in fh if line.strip()}
        known = {n for name, _ in proteins for n in (name, name.split("__")[0])}
        if controls - known:
            print(f"warning: {len(controls - known)} of {len(controls)} controls are not in the FASTA file")
    twins = make_twins(proteins, controls, a.seed)
    n_twin, n_real = measure_ratio(proteins, twins, a.amino_acids)
    if not n_real:
        sys.exit("no searchable readthrough peptides in the FASTA file")
    with open(a.out_fasta, "w") as fh:
        fh.writelines(f">{name}\n{seq}\n" for name, seq in proteins + twins)
    with open(a.out_ratio, "w") as fh:
        fh.write("twin_peptides\treal_peptides\tratio_r\tseed\tamino_acids\n"
                 f"{n_twin}\t{n_real}\t{n_twin / n_real:.6f}\t{a.seed}\t{a.amino_acids}\n")
    print(f"searchable peptides: {n_twin} twin, {n_real} real; r = {n_twin / n_real:.4f}")


def run_fdp(a):
    if a.ratio <= 0:
        sys.exit("--ratio must be above 0")
    if a.table:
        rows = [(path, count_table(path, a.column)) for path in a.table]
    else:
        rows = [("counts", {"target": a.counts[0], "entrapment": a.counts[1], "ambiguous": "NA"})]
    print("input\tN_T\tN_E\tambiguous\tr\tFDP_percent")
    for source, c in rows:
        total = c["target"] + c["entrapment"]
        fdp = f"{100 * min(1, c['entrapment'] * (1 + 1 / a.ratio) / total):.2f}" if total else "NA"
        print(source, c["target"], c["entrapment"], c["ambiguous"], a.ratio, fdp, sep="\t")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    t = sub.add_parser("twins", help="make the twins and measure r")
    t.add_argument("--fasta", required=True, help="proteins with X at the stop codon (step 1 of build_scr_database.py)")
    t.add_argument("--controls", help="ultrastop controls: protein names or transcript IDs, first column")
    t.add_argument("--out-fasta", required=True, help="output: proteins and twins")
    t.add_argument("--out-ratio", required=True, help="output: table with r")
    t.add_argument("--seed", type=int, default=0)
    t.add_argument("--amino-acids", default="ACDEFGHIKLMNPQRSTVWY",
                   help="amino acids put at the stop codon (default: the 20 standard ones); "
                        "use the same in build_scr_database.py")
    t.set_defaults(run=run_twins)
    f = sub.add_parser("fdp", help="calculate the false discovery proportion")
    source = f.add_mutually_exclusive_group(required=True)
    source.add_argument("--table", nargs="+", help="accepted identifications, twins included, decoys removed "
                                                   "(.tsv or .csv); one result per file")
    source.add_argument("--counts", nargs=2, type=int, metavar=("N_T", "N_E"), help="counts instead of a table")
    f.add_argument("--column", default="Mapped_transcripts", help="column with the protein names, separated by ;")
    f.add_argument("--ratio", type=float, required=True, help="r from the command twins")
    f.set_defaults(run=run_fdp)
    a = p.parse_args()
    a.run(a)


if __name__ == "__main__":
    main()
