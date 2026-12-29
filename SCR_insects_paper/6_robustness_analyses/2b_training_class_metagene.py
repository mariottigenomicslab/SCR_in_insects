#!/usr/bin/env python
"""
Training classes and expression - figure data for
Supplementary Figure S05/S07: aggregated Ribo-seq profiles (metagene) that add the two TRAINING classes (conserved SCR =
positives, ultrastop = negatives) to the Figure 1F groups.

Category: analysis of the revised paper (figure data). No BAM access: reuses the per-library window arrays of
`c10_metagene.py quantify` and applies the SAME aggregation as `c10_metagene.py aggregate` (Figure 1F): cross-sample
mean per transcript, transcripts with any missing position in the window dropped, 5 % trimmed mean across the genes
of a group. All libraries pooled (as Fig. 1F), projects in --exclude-projects left out (V05 Fig. 1F: Chen2017, S9).

Groups (groups overlap: conserved SCR genes are also atlas candidates)
  Conserved SCR  training positives: gene_sets/training_genes class YES (or all conserved_SCR labels, see --classes)
  Ultrastop      training negatives: class NO
  Tier 1,2 / Tier 3,4   tier_group of the scored table (as Fig. 1F)
  non SCR        feature-table transcripts with natural extension length >= 30, not scored, not ultrastop (as Fig. 1F;
                 ultrastop = all transcripts of the --ultrastop feature table, as Fig. 1F)
Usage: python -I workflow/scripts/r03_training_class_metagene.py --quant DIR --scored T3.tsv --feature-table FT.tsv
          --training training_genes.tsv --ultrastop US.tsv --out OUT.tsv [--exclude-projects Chen2017]
          [--match transcript|gene --gene-table TX_GENE.tsv] [--training-only]
  --training: table with gene_ID and class (YES/NO) = the genes the classifiers were trained on.
  --match gene (2026-12-04): the metagene arrays hold ONE transcript per gene (metagene annotation), often not the ML
    feature-table transcript (V05: only 454 of 762 training genes matched by transcript ID; 756 by gene). With
    --match gene the training classes take the array transcript of each training gene (gene_ID via --gene-table,
    transcript<TAB>gene<TAB>length, no header). Tier / non-SCR groups keep transcript matching (as Fig. 1F).
  --training-only: only the two training classes (Conserved SCR, Ultrastop) are aggregated.
  --weights W.tsv (2026-12-04; needs --training-only): gene_ID + w_after (A1w expression weights, from
    workflow/figures/r03_expression_weighting.R figure_data_weights.tsv). All groups are then aggregated with a WEIGHTED
    5 % trimmed mean (fractional trimming of 5 % of the total weight at each end, then weighted mean; unweighted groups
    use weight 1), and a third group "Ultrastop (expression-weighted)" is added. The unweighted lines of this mode use the
    same function, so before/after are like-for-like (they can differ slightly from scipy's integer trimming).
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import trim_mean

p = argparse.ArgumentParser()
for k in ["--quant", "--scored", "--feature-table", "--training", "--ultrastop", "--out"]: p.add_argument(k, required=True)
p.add_argument("--exclude-projects", default="")
p.add_argument("--match", choices=["transcript", "gene"], default="transcript"); p.add_argument("--gene-table", default="")
p.add_argument("--training-only", action="store_true"); p.add_argument("--weights", default="")
a = p.parse_args()
if os.path.exists(a.out): sys.exit(f"exists, refusing to overwrite: {a.out}")
WIN = {"UTR5": 48, "CDS": 30, "UTR3_first": 30, "UTR3_last": 24, "region_after_stop": 30}
POS = {"UTR5": np.arange(-24, 24), "CDS": np.arange(-30, 0), "UTR3_first": np.arange(1, 31),
       "UTR3_last": np.arange(-24, 0), "region_after_stop": np.arange(1, 31)}

tx = pd.read_csv(os.path.join(a.quant, "transcripts.tsv"), sep="\t"); ids = tx.transcript_id.astype(str).values
smp = pd.read_csv(os.path.join(a.quant, "samples.tsv"), sep="\t")
smp = smp[~smp.project.isin([x for x in a.exclude_projects.split(",") if x])]
sc = pd.read_csv(a.scored, sep="\t")
ft_all = pd.read_csv(a.feature_table, sep="\t")
ft = ft_all[ft_all["length"] >= 30]
ultra_fig1f = set(pd.read_csv(a.ultrastop, sep="\t")["transcript_id"].astype(str))
tr = pd.read_csv(a.training, sep="\t")
if a.match == "transcript":
    g2t = ft_all.drop_duplicates("gene_ID").set_index("gene_ID")["transcript_id"].astype(str)
    missing = set(tr.gene_ID) - set(g2t.index)
    if missing: sys.exit(f"{len(missing)} training genes without a transcript in the feature table")
else:
    gt = pd.read_csv(a.gene_table, sep="\t", header=None, names=["tx", "gene", "len"]).astype({"tx": str})
    t2g = dict(zip(gt.tx, gt.gene)); arr = pd.Series(ids)
    g = arr.map(t2g); assert g.notna().all() and not g.duplicated().any(), "array transcripts must map to unique genes"
    g2t = pd.Series(arr.values, index=g.values)
    tr = tr[tr.gene_ID.isin(g2t.index)]
    print(f"gene matching: training genes in the arrays: {len(tr)} (YES {sum(tr['class'] == 'YES')}, NO {sum(tr['class'] == 'NO')})")

t12 = sc.tier_group.astype(str).isin(["tier1", "tier2"])
groups = {
    "Conserved SCR": set(g2t[tr.loc[tr["class"] == "YES", "gene_ID"]]),
    "Ultrastop": set(g2t[tr.loc[tr["class"] == "NO", "gene_ID"]]),
    "Tier 1,2": set(sc.loc[t12, "transcript_id"].astype(str)),
    "Tier 3,4": set(sc.loc[~t12, "transcript_id"].astype(str)),
}
groups["non SCR"] = set(ft.transcript_id.astype(str)) - set(sc.transcript_id.astype(str)) - ultra_fig1f
if a.training_only: groups = {k: groups[k] for k in ["Conserved SCR", "Ultrastop"]}
WT = {}
if a.weights:
    assert a.training_only and a.match == "gene", "--weights needs --training-only --match gene"
    wt = pd.read_csv(a.weights, sep="\t")
    wt = wt[wt.gene_ID.isin(g2t.index)]
    WT["Ultrastop (expression-weighted)"] = pd.Series(wt.w_after.values, index=g2t[wt.gene_ID].values)
    groups["Ultrastop (expression-weighted)"] = set(g2t[wt.loc[wt["class"] == "Ultrastop", "gene_ID"]])
    assert groups["Ultrastop (expression-weighted)"] == groups["Ultrastop"]

def wtrim_mean(m, w, prop=0.05):
    """weighted trimmed mean per column: remove prop of the total weight at each end (fractionally), weighted mean of the rest"""
    out = np.empty(m.shape[1])
    for j in range(m.shape[1]):
        o = np.argsort(m[:, j], kind="mergesort"); x = m[o, j]; ww = w[o]; W = ww.sum(); T = prop * W
        hi = np.cumsum(ww); lo = hi - ww
        keep = np.clip(np.minimum(hi, W - T) - np.maximum(lo, T), 0, None)    # weight of each element inside [T, W - T]
        out[j] = (keep * x).sum() / keep.sum()
    return out
print(f"{len(smp)} libraries; group sizes before window filters:", {k: len(v) for k, v in groups.items()})

files = [os.path.join(a.quant, f"{pr}__{sa}.npz") for pr, sa in zip(smp.project, smp["sample"])]
rows = []
for k in WIN:
    acc = None
    for f in files:
        with np.load(f) as z:
            acc = z[k] if acc is None else acc + z[k]
    mean = acc / len(files)
    for g, gset in groups.items():
        sel = np.isin(ids, list(gset)); m = mean[sel]; ok = ~np.isnan(m).any(axis=1); m = m[ok]
        if a.weights:
            w = WT[g].reindex(ids[sel][ok]).values if g in WT else np.ones(m.shape[0])
            v = wtrim_mean(m, w) if m.shape[0] else np.full(WIN[k], np.nan)
        else:
            v = trim_mean(m, 0.05, axis=0) if m.shape[0] else np.full(WIN[k], np.nan)
        rows += [(len(files), k, g, m.shape[0], int(pp), float(vv)) for pp, vv in zip(POS[k], v)]
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
pd.DataFrame(rows, columns=["n_samples", "window", "group", "n_transcripts", "position", "density"]).to_csv(a.out, sep="\t", index=False)
print("written", a.out)
