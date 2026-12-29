#!/usr/bin/env python
"""
Metagene profiles by nuclease for Supplementary Figures S9 (cumulative score thresholds) and S11 (tiers + controls).
Category: figure data for any analysis version. No BAM access: reuses the per-library window arrays written by
`metagene.py quantify` (<quant dir>/<project>__<sample>.npz + transcripts.tsv + samples.tsv) and applies the SAME
aggregation as `metagene.py aggregate` (cross-sample mean per transcript, then 5 % trimmed mean across the genes of
a group, transcripts with any missing position in the window dropped), separately for each nuclease.

Nuclease per project (Supplementary Table T1, docs/manuscript/media-2.xlsx): MNase = Dunn2013, Luo2018, Zhang2018,
Jang2021; RNase I = Patraquim2020, Pamudurti2017, Eichhorn2016, Kronja2014; RNase T1 = Chen2017 (the only RNase T1 study;
kept here as in the published S9/S11 - decision S9 concerns main Fig. 1F only).
Groups
  tier_pairs Tier 1,2 / Tier 3,4 / ultra stop / non SCR = the four Fig. 1F groups (published S11 legend)
  tiers      tier1..tier4 from the scored table (T3 tier_group; for the published 15-point table without score_max the
             tier is recomputed 12/8/4), ultrastop = all transcripts of the ultrastop feature table (as Fig. 1F),
             nSCR = feature-table transcripts with extension length >= 30 not in the other groups (as Fig. 1F)
  thresholds score > 2, 4, 6, 8, 10, 12 (cumulative, candidates of the scored table)
Usage: python3 -I 0_upstream_processing/metagene_profiles/metagene_groups.py --quant DIR --scored T3.tsv --feature-table FT.tsv
          --ultrastop US.tsv --out OUT.tsv
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import trim_mean

p = argparse.ArgumentParser()
p.add_argument("--quant", required=True); p.add_argument("--scored", required=True)
p.add_argument("--feature-table", required=True); p.add_argument("--ultrastop", required=True); p.add_argument("--out", required=True)
a = p.parse_args()
if os.path.exists(a.out): sys.exit(f"exists, refusing to overwrite: {a.out}")
WIN = {"UTR5": 48, "CDS": 30, "UTR3_first": 30, "UTR3_last": 24, "region_after_stop": 30}
POS = {"UTR5": np.arange(-24, 24), "CDS": np.arange(-30, 0), "UTR3_first": np.arange(1, 31),
       "UTR3_last": np.arange(-24, 0), "region_after_stop": np.arange(1, 31)}
NUC = {"Dunn2013": "MNase", "Luo2018": "MNase", "Zhang2018": "MNase", "Jang2021": "MNase",
       "Patraquim2020": "RNase I", "Pamudurti2017": "RNase I", "Eichhorn2016": "RNase I", "Kronja2014": "RNase I",
       "Chen2017": "RNase T1"}
tx = pd.read_csv(os.path.join(a.quant, "transcripts.tsv"), sep="\t"); ids = tx.transcript_id.astype(str).values
smp = pd.read_csv(os.path.join(a.quant, "samples.tsv"), sep="\t")
missing = set(smp.project) - set(NUC)
if missing: sys.exit(f"no nuclease for projects {missing}")
sc = pd.read_csv(a.scored, sep="\t")
if "score_max" not in sc.columns and not any(c.startswith("ax_") and c.endswith("_score") for c in sc.columns):
    s = sc.final_score
    sc["tier_group"] = np.select([s >= 12, s >= 8, s >= 4], ["tier1", "tier2", "tier3"], "tier4")
sc = sc[sc.how_many_models_predicted != 0]
ft = pd.read_csv(a.feature_table, sep="\t"); ft = ft[ft["length"] >= 30]
ultra = set(pd.read_csv(a.ultrastop, sep="\t")["transcript_id"].astype(str))
groups = {}
for t in ["tier1", "tier2", "tier3", "tier4"]:
    groups[("tiers", t)] = set(sc.loc[sc.tier_group.astype(str) == t, "transcript_id"].astype(str))
groups[("tiers", "ultra stop")] = ultra
groups[("tiers", "nSCR")] = set(ft.transcript_id.astype(str)) - set(sc.transcript_id.astype(str)) - ultra
t12 = sc.tier_group.astype(str).isin(["tier1", "tier2"])          # published S11 = the four Fig. 1F groups
groups[("tier_pairs", "Tier 1,2")] = set(sc.loc[t12, "transcript_id"].astype(str))
groups[("tier_pairs", "Tier 3,4")] = set(sc.loc[~t12, "transcript_id"].astype(str))
groups[("tier_pairs", "ultra stop")] = ultra
groups[("tier_pairs", "non SCR")] = groups[("tiers", "nSCR")]
for thr in [2, 4, 6, 8, 10, 12]:
    groups[("thresholds", f"Score > {thr}")] = set(sc.loc[sc.final_score > thr, "transcript_id"].astype(str))
rows = []
for nuc in ["RNase I", "MNase", "RNase T1"]:
    s = smp[smp.project.map(NUC) == nuc]
    files = [os.path.join(a.quant, f"{pr}__{sa}.npz") for pr, sa in zip(s.project, s["sample"])]
    if not files:                                  # e.g. RNase T1 after GSE99920 is excluded (V06): no row for this nuclease
        continue
    for k in WIN:
        acc = None
        for f in files:
            with np.load(f) as z:
                acc = z[k] if acc is None else acc + z[k]
        mean = acc / len(files)
        for (kind, g), gset in groups.items():
            m = mean[np.isin(ids, list(gset))]; m = m[~np.isnan(m).any(axis=1)]
            v = trim_mean(m, 0.05, axis=0) if m.shape[0] else np.full(WIN[k], np.nan)
            rows += [(kind, nuc, len(files), k, g, m.shape[0], int(pp), float(vv)) for pp, vv in zip(POS[k], v)]
pd.DataFrame(rows, columns=["grouping", "nuclease", "n_samples", "window", "group", "n_transcripts", "position", "density"]).to_csv(a.out, sep="\t", index=False)
print("written", a.out)
