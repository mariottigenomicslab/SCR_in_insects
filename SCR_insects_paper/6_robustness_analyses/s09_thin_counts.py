#!/usr/bin/env python
"""
Supplementary Figure S9, part 2 - in-silico read thinning: simulate lower expression of well-covered genes with known labels.

Biological purpose
    The classifier's training genes cover a limited expression range. To learn how well SCR and non-SCR genes can
    be told apart at LOW expression, reads of well-covered training genes are removed at random, so the same gene
    "looks" 2x, 5x, ... 100x less expressed, while its label is still known.

Method
    Input = step 2 per-library, per-nucleotide densities (reads per million mapped alignments, RPM).
    For P-site-mapped libraries these are exact whole read counts x 1e6 / library total, so
        raw   = RPM x total / 1e6         (checked to be integer, tolerance 1e-6)
        kept  ~ Binomial(raw, 1 / factor)  independently per nucleotide and library (= keeping each read with p = 1/f)
        RPM'  = kept x 1e6 / total         (library totals unchanged -> the gene looks less expressed)
    Centre-mapped libraries (Chen2017, RNase T1) store fractional values and cannot be thinned exactly; this script
    refuses them (the final analysis uses 67 libraries, all P-site mapped).
    factor = 1 copies the counts unchanged (control: must reproduce the original features exactly).

Output
    A folder in the layout of step 2, readable by 2_riboseq_processing/4_aggregate_features.py. Each copy gets the transcript ID
    "<tid>__f<factor>_r<rep>"; arrays are stored compressed (mostly zeros).

Usage: see s09_coverage_thinning.sh (seed used for the paper: 20261216)
"""
import argparse, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="indir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--transcripts", required=True, help="file with one transcript ID per line")
ap.add_argument("--factors", default="1,2,5,10,20,50,100")
ap.add_argument("--reps", type=int, default=3, help="random repeats per factor > 1 (factor 1 is written once)")
ap.add_argument("--seed", type=int, default=20261130)
ap.add_argument("--chunk-size", type=int, default=500)
a = ap.parse_args()
if os.path.exists(a.out) and os.listdir(a.out):
    sys.exit(f"output directory {a.out} exists and is not empty; refusing to overwrite")

tx = pd.read_csv(os.path.join(a.indir, "transcripts.tsv"), sep="\t")
smp = pd.read_csv(os.path.join(a.indir, "samples.tsv"), sep="\t")
bad = smp[~smp.mapping_rule.str.startswith("psite")]
if len(bad):
    sys.exit(f"{len(bad)} libraries are not P-site mapped (e.g. {bad.project.iloc[0]}); counts cannot be thinned exactly")
want = [l.strip() for l in open(a.transcripts) if l.strip()]
missing = set(want) - set(tx.transcript_id)
if missing:
    sys.exit(f"{len(missing)} requested transcripts not in {a.indir} (e.g. {sorted(missing)[0]})")
tx = tx[tx.transcript_id.isin(want)].reset_index(drop=True)
factors = [int(f) for f in a.factors.split(",")]

# copies, in a fixed order (deterministic given the seed)
copies = [(t, f, r) for t in tx.transcript_id for f in factors for r in (range(1, 2) if f == 1 else range(1, a.reps + 1))]
cid = lambda t, f, r: f"{t}__f{f}_r{r}"
out_tx = pd.DataFrame([{"transcript_id": cid(t, f, r), "source_transcript": t, "factor": f, "rep": r} for t, f, r in copies])
out_tx["chunk"] = np.arange(len(out_tx)) // a.chunk_size
lens = tx.set_index("transcript_id")[["len_main", "len_second", "len_downstream"]]
out_tx = out_tx.join(lens, on="source_transcript")
os.makedirs(a.out, exist_ok=True)
out_tx[["transcript_id", "chunk", "len_main", "len_second", "len_downstream", "source_transcript", "factor", "rep"]] \
    .to_csv(os.path.join(a.out, "transcripts.tsv"), sep="\t", index=False)
smp.to_csv(os.path.join(a.out, "samples.tsv"), sep="\t", index=False)

src_chunk = tx.set_index("transcript_id")["chunk"].to_dict()
rng = np.random.default_rng(a.seed)
max_dev = 0.0
for i, (p, s, total) in enumerate(zip(smp.project, smp["sample"], smp.mapped_alignments_in_index)):
    sdir = os.path.join(a.indir, "counts", f"{p}__{s}")
    loaded = {c: np.load(os.path.join(sdir, f"chunk_{c:03d}.npz")) for c in sorted(set(src_chunk.values()))}
    odir = os.path.join(a.out, "counts", f"{p}__{s}"); os.makedirs(odir)
    for c, sub in out_tx.groupby("chunk", sort=True):
        arrays = {}
        for t, f, r, new in zip(sub.source_transcript, sub.factor, sub.rep, sub.transcript_id):
            for reg in ("main_", "second_", "downstream_"):
                rpm = loaded[src_chunk[t]][reg + t]
                raw = rpm * total / 1e6
                k = np.rint(raw)
                max_dev = max(max_dev, float(np.abs(raw - k).max()) if raw.size else 0.0)
                kept = k if f == 1 else rng.binomial(k.astype(np.int64), 1.0 / f).astype(np.float64)
                arrays[reg + new] = rpm.copy() if f == 1 else kept * 1e6 / total   # f = 1: bit-identical copy
        np.savez_compressed(os.path.join(odir, f"chunk_{c:03d}.npz"), **arrays)
    print(f"[{i + 1}/{len(smp)}] {p} {s}", file=sys.stderr, flush=True)
if max_dev > 1e-6:
    sys.exit(f"counts are not whole reads (max deviation {max_dev:.2e}); thinning would be invalid")
print(f"{len(tx)} transcripts x {len(factors)} factors -> {len(out_tx)} copies x {len(smp)} libraries; "
      f"max deviation from integer counts {max_dev:.1e}", file=sys.stderr)
