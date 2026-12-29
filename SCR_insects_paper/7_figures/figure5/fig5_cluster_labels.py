#!/usr/bin/env python3
"""Cluster labels C1..C8 for a Fig. 5 page built without the published hand-made marks.
Measures the heatmap row bands on the rendered page (gaps = rows white across the whole matrix), assigns them to the
clusters in heatmap order (slice k = cluster k, top to bottom; cluster_pct.tsv of the tracks script) and checks that the
measured band heights are proportional to the gene counts (max deviation 15 %); if not, no labels are written.
Usage: python3 -I fig5_cluster_labels.py <page.pdf> <cluster_pct.tsv> <placements_in.json> <placements_out.json>"""
import json, os, subprocess, sys, tempfile
page, pct, pin, pout = sys.argv[1:5]
DPI = 144; SC = DPI / 72; X0, X1 = 33, 216; YMIN, YMAX = 70, 445; MINGAP = 3.4; LABEL_X = 333.0
tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "tmp"))
subprocess.run(["pdftoppm", "-r", str(DPI), "-gray", "-singlefile", page, os.path.join(tmp, "p")], check=True)
d = open(os.path.join(tmp, "p.pgm"), "rb").read(); hdr = d.split(b"\n", 3); w, h = map(int, hdr[1].split()); px = hdr[3]
nonwhite = [any(b < 250 for b in px[y * w + int(X0 * SC): y * w + int(X1 * SC)]) for y in range(h)]
runs, s = [], None
for y, v in enumerate(nonwhite + [False]):
    if v and s is None: s = y
    if not v and s is not None: runs.append((s / SC, y / SC)); s = None
runs = [r for r in runs if YMIN <= r[0] <= YMAX]
gaps = [(a[1], b[0]) for a, b in zip(runs, runs[1:]) if b[0] - a[1] >= MINGAP]
n = [int(l.split("\t")[1]) for l in open(pct).read().splitlines()[1:]]
plc = json.load(open(pin))
if len(gaps) != len(n) - 1:
    print(f"WARNING: {len(gaps)} band gaps found, {len(n) - 1} expected - no cluster labels"); json.dump(plc, open(pout, "w"), indent=1); sys.exit(0)
inner = [(gaps[i][1], gaps[i + 1][0]) for i in range(len(gaps) - 1)]          # clusters 2 .. n-1: both edges measured
k = sum(b - a for a, b in inner) / sum(n[1:-1])
bands = [(gaps[0][0] - k * n[0], gaps[0][0])] + inner + [(gaps[-1][1], gaps[-1][1] + k * n[-1])]
dev = max(abs((b - a) / (k * m) - 1) for (a, b), m in zip(inner, n[1:-1]))
if dev > 0.15:
    print(f"WARNING: band heights deviate {dev:.0%} from gene counts - no cluster labels"); json.dump(plc, open(pout, "w"), indent=1); sys.exit(0)
plc["_labels"] = [{"x": LABEL_X, "y": round((a + b) / 2 + 2.5, 2), "text": f"C{i + 1}", "size": 7} for i, (a, b) in enumerate(bands)]
plc["_bands"] = [[round(a, 3), round(b, 3)] for a, b in bands]   # pt from top, one per cluster (used by fig5_annotation_overlay.R)
plc["_labels_note"] = f"measured bands (pt from top) {[(round(a, 1), round(b, 1)) for a, b in bands]}; {k:.3f} pt/gene; max deviation {dev:.1%}"
json.dump(plc, open(pout, "w"), indent=1); print("cluster labels:", plc["_labels_note"])
