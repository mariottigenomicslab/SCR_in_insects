#!/usr/bin/env python
"""Raw P-site counts of the region behind each extension (at most 114 nt; drop-off control), per gene and library, from the shipped
per-library P-site profiles (riboseq_unique_counts/c03/all): sum of the region (RPM) x mapped alignments / 1e6.
Same calculation as the 114nt table (variant V2) of the original analysis folder's workflow/scripts/c21_counts_from_c03.py. That script also
drops genes that are absent from an older table; here all genes are written and u2_ultrastop_metrics_calls.R keeps those of the FPKM table.
The columns Chr, Start, End and Strand, which u2 discards, are written empty.
Usage: python -I downstream_counts.py <c03/all> <out.tsv>"""
import csv, os, sys
import numpy as np
c03, out = sys.argv[1:3]
S = list(csv.DictReader(open(f"{c03}/samples.tsv"), delimiter="\t")); T = list(csv.DictReader(open(f"{c03}/transcripts.tsv"), delimiter="\t"))
S = [r for r in S if r["project"] != "Chen2017"]   # GSE99920 is excluded from the final analysis (67 libraries, as step 2.4)
val = {}
for r in S:
    d = f"{c03}/counts/{r['project']}__{r['sample']}"; f = float(r["mapped_alignments_in_index"]) / 1e6; v = val[r["sample"]] = {}
    for fn in sorted(x for x in os.listdir(d) if x.endswith(".npz")):
        z = np.load(os.path.join(d, fn))
        for k in z.files:
            reg, t = k.split("_", 1)
            if reg == "downstream": v[t] = float(z[k].sum()) * f
with open(out, "w") as o:
    o.write("\t".join(["cds_id", "Chr", "Start", "End", "Strand", "length"] + [r["sample"] + ".gene.counts.CDS" for r in S]) + "\n")
    for t in T:
        i = t["transcript_id"]
        o.write("\t".join([i, "", "", "", "", t["len_downstream"]] + [str(round(val[r["sample"]].get(i, 0.0), 6)) for r in S]) + "\n")
print("genes", len(T), "libraries", len(S))
