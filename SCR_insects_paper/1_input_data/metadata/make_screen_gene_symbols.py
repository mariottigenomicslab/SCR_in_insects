#!/usr/bin/env python3
"""Gene symbol of every FlyBase gene ID in the screen library (used by steps 5.3 and 5.9: Fig. 3 G, S22, S23, S27, S28).
symbol = current symbol from Bioconductor org.Dm.eg.db 3.21.0; FlyBase r5.57 symbol for gene IDs not in that package.
Output: two columns without header (symbol, gene_ID).
Usage (from SCR_insects_paper/): python3 -I 1_input_data/metadata/make_screen_gene_symbols.py \
  ../SCR_figures_RStudio/data/processed/gene_symbols_org.Dm.eg.db_3.21.0.tsv.gz \
  1_input_data/annotation/flybase_r5.57_genes.tsv 1_input_data/metadata/T9_inputs.tsv.gz <output.tsv>
"""
import csv, gzip, sys
def rows(p):
    f = gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")
    return csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
org, r557, screen, out = sys.argv[1:5]
current = {r["gene_ID"]: r["symbol"] for r in rows(org) if r["symbol"] not in ("", "NA")}
old = {r["gene_ID"]: r["symbol"] for r in rows(r557)}
ids = sorted({r["gene_ID"] for r in rows(screen) if r["gene_ID"].startswith("FBgn")})   # skips the 14 mammalian elements
missing = [g for g in ids if g not in current and g not in old]
if missing:
    sys.exit("STOP: no symbol for " + ", ".join(missing))
with open(out, "w", encoding="utf-8") as f:
    f.writelines(f"{current.get(g) or old[g]}\t{g}\n" for g in ids)
print(len(ids), "genes;", sum(g not in current for g in ids), "with the r5.57 symbol")
