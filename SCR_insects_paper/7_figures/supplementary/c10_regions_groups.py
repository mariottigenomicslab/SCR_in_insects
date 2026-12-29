#!/usr/bin/env python
"""
Aggregate the per-sample outputs of c10_regions.py for Suppl. Figs S25-S28 and S02 (any analysis version).
Category: figure data of the revised paper (corrected processing; groups of the version given by --scored).
  regions  per transcript x nuclease (MNase = Dunn2013, Luo2018, Zhang2018, Jang2021; RNaseI = Patraquim2020,
           Pamudurti2017, Eichhorn2016, Kronja2014): cross-sample mean of the per-sample region / window means
           (= region mean of the cross-sample mean vector of the v1 scripts) -> <out>/regions_by_nuclease.tsv
  S02      per read-length range x window x group: cross-sample mean per transcript (all samples), transcripts whose
           window is absent or all-zero dropped, 5 % trimmed mean across transcripts (v1 ..._with_different_lengths.py)
           groups (v1): Tier 1,2 / Tier 3,4 (scored table, >= 1 model; T3 tier_group, or 12/8/4 when the table has no
           score_max), Ultra stop = all transcripts of the ultrastop feature table, Non-SCR = all quantified transcripts
           not in the other groups. As in v1 the tier groups are not made disjoint from Ultra stop, and groups are
           GENE sets mapped to the metagene GTF transcript of each gene (regions table carries gene_ID for the same join).
           -> <out>/S02_profiles.tsv
Usage: python -I workflow/scripts/c10_regions_groups.py --quant DIR --scored T3.tsv --ultrastop US.tsv --out OUTDIR [--gtf GTF]
If the --quant arrays have no "fiveprime" (c10_regions_from_profiles.py, V06), only regions_by_nuclease.tsv is written.
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import trim_mean

p = argparse.ArgumentParser()
p.add_argument("--quant", required=True); p.add_argument("--scored", required=True)
p.add_argument("--ultrastop", required=True); p.add_argument("--out", required=True)
p.add_argument("--gtf", default="data/inputs/figures/main_orf_CDS_UTR_appris_selected_one_transcript_per_gene_corrected_suitable_for_metagene.gtf")
a = p.parse_args()
o1, o2 = os.path.join(a.out, "regions_by_nuclease.tsv"), os.path.join(a.out, "S02_profiles.tsv")
if os.path.exists(o1) or os.path.exists(o2): sys.exit("exists, refusing to overwrite")
os.makedirs(a.out, exist_ok=True)
REG_COLS = ["mean_5UTR", "mean_CDS", "mean_3UTR", "mean_UTR5_last24_w1", "mean_UTR5_last24_w2", "mean_UTR5_last24_w3",
            "mean_CDS_first24_w1", "mean_CDS_first24_w2", "mean_CDS_first24_w3", "mean_UTR3_first30_w1"]
S02_WIN = [("around start", np.arange(-24, 24)), ("60 nt before 1st stop", np.arange(-60, 0)),
           ("30 nt after 1st stop", np.arange(1, 31)), ("24 nt before 2nd stop", np.arange(-24, 0)),
           ("30 nt after 2nd stop", np.arange(1, 31))]
RANGES = ["20_22", "20_26", "26_28", "28_35", "35_40", "20_40"]
NUC = {"Dunn2013": "MNase", "Luo2018": "MNase", "Zhang2018": "MNase", "Jang2021": "MNase",
       "Patraquim2020": "RNaseI", "Pamudurti2017": "RNaseI", "Eichhorn2016": "RNaseI", "Kronja2014": "RNaseI"}
tx = pd.read_csv(os.path.join(a.quant, "transcripts.tsv"), sep="\t"); ids = tx.transcript_id.astype(str).values
import re
T2G = {}
for line in open(a.gtf):
    mm = re.search(r'gene_id "?([^";]+)"?; transcript_id "?([^";]+)"?', line)
    if mm: T2G[mm.group(2)] = mm.group(1)
G2T = {g: t for t, g in T2G.items()}                     # one transcript per gene in the metagene GTF
genes = np.array([T2G.get(t, "") for t in ids])
smp = pd.read_csv(os.path.join(a.quant, "samples.tsv"), sep="\t")
if set(smp.project) - set(NUC): sys.exit(f"no nuclease for {set(smp.project) - set(NUC)}")
files = [os.path.join(a.quant, f"{pr}__{sa}.npz") for pr, sa in zip(smp.project, smp["sample"])]
# ---- regions ----
rows = []
for nuc in ["MNase", "RNaseI"]:
    fs = [f for f, pr in zip(files, smp.project) if NUC[pr] == nuc]
    if not fs: continue
    acc = None
    for f in fs:
        with np.load(f) as z: acc = z["psite_means"] if acc is None else acc + z["psite_means"]
    d = pd.DataFrame(acc / len(fs), columns=REG_COLS); d.insert(0, "n_samples", len(fs)); d.insert(0, "nuclease", nuc)
    d.insert(0, "gene_ID", genes); d.insert(0, "transcript_id", ids); rows.append(d)
pd.concat(rows).to_csv(o1, sep="\t", index=False)
with np.load(files[0]) as z: HAS_S02 = "fiveprime" in z.files
if not HAS_S02:                                            # V06 single-pass regions (c10_regions_from_profiles.py): no 5'-end profiles
    print("written", o1, "(no fiveprime arrays in --quant: S02 skipped)"); sys.exit(0)
# ---- S02 ----
sc = pd.read_csv(a.scored, sep="\t")
if "score_max" not in sc.columns and not any(c.startswith("ax_") and c.endswith("_score") for c in sc.columns):
    s = sc.final_score; sc["tier_group"] = np.select([s >= 12, s >= 8, s >= 4], ["tier1", "tier2", "tier3"], "tier4")
sc = sc[sc.how_many_models_predicted != 0]
t12 = sc.tier_group.astype(str).isin(["tier1", "tier2"])
ultra = set(pd.read_csv(a.ultrastop, sep="\t")["transcript_id"].astype(str))
# v1 (..._with_different_lengths.py): groups are GENE sets mapped to the metagene GTF transcript of each gene
# (the scored table's transcript is often another isoform); ultra stop transcripts -> genes -> GTF transcripts
tog = lambda gs: {G2T[g] for g in gs if g in G2T}
ultra_g = {T2G.get(t, t) for t in ultra}
G = {"Tier 1,2": tog(set(sc.loc[t12, "gene_ID"].astype(str))), "Tier 3,4": tog(set(sc.loc[~t12, "gene_ID"].astype(str))),
     "Ultra stop": tog(ultra_g)}
G["Non-SCR"] = set(ids) - G["Tier 1,2"] - G["Tier 3,4"] - G["Ultra stop"]
acc, pres = None, None
for f in files:
    with np.load(f) as z:
        acc = z["fiveprime"].astype(np.float64) if acc is None else acc + z["fiveprime"]; pres = z["window_present"]
mean = acc / len(files)                                    # ranges x tx x 192
out, off = [], 0
for wi, (wname, pos) in enumerate(S02_WIN):
    n = len(pos)
    for ri, rg in enumerate(RANGES):
        M = mean[ri][:, off:off + n]
        for g, gs in G.items():
            sel = np.isin(ids, list(gs)) & pres[:, wi]
            m = M[sel]; m = m[~np.all(m == 0, axis=1)]
            v = trim_mean(m, 0.05, axis=0) if m.shape[0] else np.zeros(n)
            out += [(rg, wname, g, m.shape[0], int(pp), float(vv)) for pp, vv in zip(pos, v)]
    off += n
pd.DataFrame(out, columns=["read_lengths", "window", "group", "n_transcripts", "position", "density"]).to_csv(o2, sep="\t", index=False)
print("written", o1, o2)
