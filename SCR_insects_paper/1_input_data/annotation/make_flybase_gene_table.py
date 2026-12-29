#!/usr/bin/env python3
"""Gene symbol and full name per FlyBase gene ID, from the FlyBase r5.57 GFF (used by step 8: T3, T6).
symbol    = GFF attribute Name
gene_name = GFF attribute fullname; the symbol when FlyBase r5.57 gives no full name (e.g. CG genes)
Usage: python3 -I make_flybase_gene_table.py <dmel-all-r5.57.gff.gz> <out_dir>
"""
import gzip, hashlib, html, os, sys, urllib.parse
gff, out = sys.argv[1], sys.argv[2]
genes, tx = {}, []
with gzip.open(gff, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("##FASTA"):
            break
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or c[1] != "FlyBase":
            continue
        a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        i = a.get("ID", "")
        if c[2] == "gene":
            s = urllib.parse.unquote(a["Name"])
            genes[i] = (s, html.unescape(urllib.parse.unquote(a.get("fullname", ""))) or s)
        elif i.startswith("FBtr"):
            tx.append((i, a.get("Parent", "")))
def write(name, header, rows):
    p = os.path.join(out, name)
    with open(p, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return p
p1 = write("flybase_r5.57_genes.tsv", ["gene_ID", "symbol", "gene_name"], [(g, *genes[g]) for g in sorted(genes)])
p2 = write("flybase_r5.57_transcripts.tsv", ["transcript_id", "gene_ID"], sorted(tx))
with open(os.path.join(out, "CHECKSUMS.md5"), "w") as f:
    for p in (gff, p1, p2):
        f.write(f"{hashlib.md5(open(p, 'rb').read()).hexdigest()}  {os.path.basename(p)}\n")
print(len(genes), "genes,", len(tx), "transcripts")
