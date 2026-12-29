#!/usr/bin/env python
# Copy of the working project's workflow/analysis/fig5_scr_calls/fig5_stage7_call_confidence/u1_extract_ultrastop_counts.py; changed: file paths. Run by run.sh (from <out>/work).
"""Ultrastop single-sample SCR metrics, step 1 (EXPLORATORY; reads saved C03a unique-read (NH1) P-site arrays only, no BAM).
Per ultrastop transcript x library (non-Chen, 67): raw P-site counts in main / second (pseudo-extension) / downstream
(drop-off control) regions and the coverage statistics of the `second` region, with the same definitions as
workflow/scripts/c21_plastid_stats_from_c03.py (stats() copied verbatim) and c21_counts_from_c03.py (counts = RPM x mapped/1e6).
Usage (project root): python -I scripts/u1_extract_ultrastop_counts.py LIBS.txt OUT.tsv.gz"""
import csv, os, sys, gzip
import numpy as np
C03 = "inputs/ultrastop_profiles"
libs = set(l.strip() for l in open(sys.argv[1]) if l.strip())
tx = list(csv.DictReader(open(f"{C03}/transcripts.tsv"), delimiter="\t"))
def stats(v):   # verbatim from c21_plastid_stats_from_c03.py
    nz = np.where(v != 0)[0]
    pct = len(nz) / len(v); q1 = len(v) / 4 - 1; q3 = len(v) / 4 * 3 - 1
    return [len(v), len(nz), pct, nz[0] if len(nz) else "NA", q1, nz[-1] if len(nz) else "NA", q3]
rows = 0
with gzip.open(sys.argv[2], "wt") as fo:
    fo.write("\t".join(["transcript_id","Custom.file.name","project","mapped_alignments","n_main","n_second","n_down","len_main","len_second","len_down",
        "total_orf_length","bp_with_non_zero","percentage_of_non_zero_bp","index_of_first_nonzero","first_quartile_of_the_length","index_of_last_nonzero","last_quartile_of_the_length"]) + "\n")
    for r in csv.DictReader(open(f"{C03}/samples.tsv"), delimiter="\t"):
        if r["sample"] not in libs: continue
        f = float(r["mapped_alignments_in_index"]) / 1e6
        acc = {"main": {}, "second": {}, "downstream": {}}
        d = f"{C03}/counts/{r['project']}__{r['sample']}"
        for fn in sorted(x for x in os.listdir(d) if x.endswith(".npz")):
            z = np.load(os.path.join(d, fn))
            for k in z.files:
                reg, t = k.split("_", 1); acc[reg][t] = z[k]
        for t in tx:
            i = t["transcript_id"]; s = acc["second"].get(i)
            if s is None or len(s) == 0: continue
            st = stats(s)
            fo.write("\t".join(str(x) for x in [i, r["sample"], r["project"], r["mapped_alignments_in_index"],
                round(float(acc["main"][i].sum()) * f, 6), round(float(s.sum()) * f, 6), round(float(acc["downstream"][i].sum()) * f, 6),
                t["len_main"], t["len_second"], t["len_downstream"]] + st) + "\n"); rows += 1
print("rows", rows)
