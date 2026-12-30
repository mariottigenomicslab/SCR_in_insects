#!/usr/bin/env python3
"""Make the two result tables of the search for stop codon mutations.

    make_tables.py REFERENCE_FOLDER RESULTS_FOLDER sites.tsv

stop_codon_mutations.tsv   every mutation found at a stop codon (all genes), with its effect and its frequency in DEST
sites_codons.tsv           for the transcripts of sites.tsv: how many reads carry the stop codon, and how many another codon
"""
import collections
import glob
import io
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pysam

REF, OUT, SITES = sys.argv[1:4]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
BASES = "TCAG"
AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AMINO_ACIDS[16 * i + 4 * j + k]
        for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
STOPS = {"TAA", "TAG", "TGA"}
KEY = ["chrom", "pos", "ref", "alt"]


def query(vcf, fields):
    return subprocess.run(["bcftools", "query", "-f", fields, vcf], check=True, capture_output=True, text=True).stdout


# ---- annotated stop codons: three positions per transcript, in the direction of the transcript
symbol = {}
for line in open(f"{REF}/genes.gtf"):
    if "\tgene\t" in line:
        text = line.split("\t")[8]
        gene = re.search(r'gene_id "([^"]+)"', text).group(1).replace("Dmel_", "")
        name = re.search(r'; gene "([^"]+)"', text)
        symbol[gene] = name.group(1) if name else gene
genome = pysam.FastaFile(f"{REF}/genome.fa")
positions, info = collections.defaultdict(set), {}
for line in open(f"{REF}/stop_codons.bed"):
    chrom, start, end, gene, tx, strand = line.rstrip("\n").split("\t")
    positions[tx].update(range(int(start) + 1, int(end) + 1))
    info[tx] = (chrom, strand, gene.replace("Dmel_", ""))
stops = []
for tx, pos in positions.items():
    chrom, strand, gene = info[tx]
    pos = sorted(pos, reverse=strand == "-")
    if len(pos) != 3:
        continue
    codon = "".join(genome.fetch(chrom, p - 1, p) for p in pos).upper()
    codon = codon.translate(COMPLEMENT) if strand == "-" else codon
    if codon in STOPS:
        stops.append((chrom, strand, symbol.get(gene, gene), tx, tuple(pos), codon))
by_position = collections.defaultdict(list)
for s in stops:
    for i, p in enumerate(s[4]):
        by_position[(s[0], p)].append((i, s))
print(f"stop codons: {len(stops)} transcripts, {len({s[2] for s in stops})} genes")

# ---- mutations found in the RNA-seq samples: one row per mutation and gene
rows = collections.defaultdict(set)
for line in query(f"{OUT}/mutations.vcf.gz", r"%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%AD]\n").splitlines():
    chrom, pos, ref, alts, qual, *depths = line.split("\t")
    pos = int(pos)
    depths = [[int(x) if x != "." else 0 for x in d.split(",")] for d in depths]
    for k, alt in enumerate(alts.split(","), start=1):
        n_ref = sum(d[0] for d in depths)
        n_alt = [d[k] if len(d) > k else 0 for d in depths]
        total = n_ref + sum(n_alt)
        for p in range(pos, pos + len(ref)):
            for i, (_, strand, gene, tx, _, codon) in by_position.get((chrom, p), []):
                if len(ref) == 1 and len(alt) == 1 and alt in "ACGT":
                    old, new = (ref, alt) if strand == "+" else (ref.translate(COMPLEMENT), alt.translate(COMPLEMENT))
                    new_codon = codon[:i] + new + codon[i + 1:]
                    effect = "stop->stop" if new_codon in STOPS else "stop->sense"
                    change = (codon, new_codon, CODE[new_codon], effect, old == "A" and new == "G")
                else:
                    change = (codon, "", "", "indel/complex", False)
                rows[(chrom, pos, ref, alt, gene, strand, *change, float(qual), n_ref, sum(n_alt),
                      sum(n_alt) / total if total else np.nan, sum(n > 0 for n in n_alt))].add(tx)
columns = KEY + ["gene", "strand", "stop_codon", "new_codon", "new_amino_acid", "effect", "A_to_G_like_RNA_editing", "QUAL",
                 "reads_reference", "reads_mutation", "fraction_mutation", "samples_with_mutation"]
table = pd.DataFrame([(*k, ",".join(sorted(v))) for k, v in rows.items()], columns=columns + ["transcripts"])

# ---- frequency of the same mutations in wild flies (DEST)
dest = pd.read_csv(io.StringIO(query(f"{OUT}/dest_stop_codons.vcf.gz", r"%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\n")), sep="\t",
                   names=KEY + ["DEST_frequency"], dtype={"chrom": str, "DEST_frequency": str})
dest["alt"], dest["DEST_frequency"] = dest.alt.str.split(","), dest.DEST_frequency.str.split(",")
dest = dest.explode(["alt", "DEST_frequency"]).drop_duplicates(KEY)
dest["DEST_frequency"] = pd.to_numeric(dest.DEST_frequency, errors="coerce")
table = table.merge(dest, on=KEY, how="left").sort_values(KEY + ["gene"])
table.to_csv(f"{OUT}/stop_codon_mutations.tsv", sep="\t", index=False)

# ---- codons carried by the reads at the stop codons of sites.tsv
sites = pd.read_csv(SITES, sep="\t", dtype=str, keep_default_na=False).set_index("transcript").amino_acid_at_stop
wanted = {(s[0], ",".join(map(str, s[4]))) for s in stops if s[3] in sites.index}
reads, samples = collections.defaultdict(collections.Counter), collections.Counter()
for path in sorted(glob.glob(f"{OUT}/codons/*.tsv.gz")):
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for chrom, pos, counts in zip(d.chrom, d.pos1_based, d.codon_counts):
        if counts and (chrom, pos) in wanted:
            reads[(chrom, pos)].update({c.split(":")[0]: int(c.split(":")[1]) for c in counts.split(",")})
            samples[(chrom, pos)] += 1
out = []
for chrom, strand, gene, tx, pos, codon in stops:
    if tx in sites.index:
        c = reads[(chrom, ",".join(map(str, pos)))]
        n = sum(c.values())
        sense = sum(m for x, m in c.items() if x not in STOPS and "N" not in x)
        out.append((gene, tx, chrom, strand, pos[0], codon, sites[tx], n, c[codon], c["CGA"], sense,
                    samples[(chrom, ",".join(map(str, pos)))], ",".join(f"{x}:{m}" for x, m in c.most_common(8))))
result = pd.DataFrame(out, columns=["gene", "transcript", "chrom", "strand", "stop_position", "stop_codon", "amino_acid_at_stop",
                                    "reads", "reads_stop_codon", "reads_CGA", "reads_sense_codon", "samples", "codons"])
result.sort_values(["gene", "transcript"]).to_csv(f"{OUT}/sites_codons.tsv", sep="\t", index=False)

# ---- main numbers
sense = table[table.effect == "stop->sense"]
arg = result[(result.stop_codon == "TGA") & result.amino_acid_at_stop.str.contains("R")]
print(f"mutations at stop codons: {len(table)} in {table.gene.nunique()} genes")
print(f"  stop codon becomes an amino acid: {len(sense)} in {sense.gene.nunique()} genes, "
      f"{sense.DEST_frequency.notna().sum()} of them also in DEST")
print(f"  in the genes of sites.tsv: {table.gene.isin(result.gene).sum()}")
print(f"UGA codons with arginine in proteomics: {len(arg)}; {arg.reads_CGA.sum()} of {arg.reads.sum()} reads carry CGA")
