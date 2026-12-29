"""Figure 5, versions other than v1, annotated page (run_fig5_version.sh --annotate): placements = the version's measured
placements (fig5_cluster_labels.py output) WITHOUT the plain "C1..C8" text labels (replaced by the overlay's circled
cluster numbers), PLUS
  - the cluster-independent hand-made elements of the published page (legends, track headers, column headers, 'Genes'
    label, nuclease legend), cropped from the vector composite fig4_MM.3.pdf at their published positions
    (config/figure5_layout/generic_reference_rects.json), placed first;
  - expression violins (if the version has them): one slice per cluster cut from the violin panel (clusters with >= 12 genes,
    the violin script's rule; facet rows located by their strip labels), scale 0.67 as in v1, placed in the right column as
    close to the cluster band as possible without overlap (y 76.3-437.5); replaces the runner's whole-panel fallback.
    Slot positions are stored as "_vio_slots" (the overlay draws the circled cluster numbers there);
  - the version's data-dependent overlay (fig5_annotation_overlay.R: cluster numbers, genes of interest, GO terms), placed last.
Usage: python3 -I fig5_annotated_placements.py <placements_labelled.json> <generic_rects.json> <overlay.pdf> <out.json> [<violin.pdf> <cluster_counts.tsv>]"""
import json, os, subprocess, sys, tempfile
import numpy as np
from PIL import Image

MM3 = os.environ.get("FIG5_MM3", "docs/manuscript/figures_original/fig4_MM.3.pdf"); W, H = 482.25, 458.37

def media(pdf):
    out = subprocess.run(["pdfinfo", "-box", pdf], capture_output=True, text=True, check=True).stdout
    return [float(t) for t in next(l for l in out.splitlines() if "MediaBox:" in l).split("MediaBox:")[1].split()[:4]]

def violin_rows(pdf, n):
    """centres of the n facet rows (pt from top), from the strip labels (x 2-50 pt); rows are equally spaced"""
    t = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "tmp"))
    subprocess.run(["pdftoppm", "-png", "-singlefile", "-r", "288", pdf, t + "/v"], check=True, stderr=subprocess.DEVNULL)
    im = np.array(Image.open(t + "/v.png").convert("L")); k = 4
    dark = (im[:, 2 * k:50 * k] < 120).any(axis=1); runs, st = [], None
    for i, d in enumerate(dark):
        if d and st is None: st = i
        if not d and st is not None: runs.append([st / k, i / k]); st = None
    m = []
    for a, b in runs:
        if m and a - m[-1][1] < 4: m[-1][1] = b
        else: m.append([a, b])
    c = [(a + b) / 2 for a, b in m if b < 392]
    d = [y - x for x, y in zip(c, c[1:]) if 40 <= y - x <= 80]
    if not d: sys.exit("STOP: violin facet rows not found in " + pdf)
    h = float(np.median(d)); best = max(c, key=lambda c0: sum(any(abs(x - (c0 + j * h)) < 3 for x in c) for j in range(n)))
    rows = [best + j * h for j in range(n)]
    if not (rows[0] - h / 2 > -1 and rows[-1] + h / 2 < 393.5): sys.exit("STOP: violin rows out of the panel: %s" % rows)
    return rows, h

def violin_xrange(pdf, rows, h):
    """x extent (pt) of the facet panel incl. its percentage labels: 54.2 to the rightmost ink in the facet rows"""
    t = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "tmp"))
    subprocess.run(["pdftoppm", "-png", "-singlefile", "-r", "288", pdf, t + "/v"], check=True, stderr=subprocess.DEVNULL)
    im = np.array(Image.open(t + "/v.png").convert("L"))[int((rows[0] - h / 2) * 4):int((rows[-1] + h / 2) * 4), :]
    return 54.2, float(np.where((im < 200).any(axis=0))[0].max() + 1) / 4 + 0.8

def unclip_row_dendrogram(out, heatmap):
    """This version's row dendrogram is deeper than the v1 crop box (its root was cut off). Take the rightmost connected ink
    block left of the box edge in the heatmap PDF (further left are the row titles) and compress it along the height axis."""
    t = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "tmp"))
    subprocess.run(["pdftoppm", "-png", "-gray", "-singlefile", "-r", "288", heatmap, t + "/h"], check=True)
    im = np.array(Image.open(t + "/h.png")); k = 4
    p = out["hm_rowdend"]; x0, y0, x1, y1 = p["box"]; d = p["dest"]
    cols = np.where((im[int(y0 * k):int(y1 * k), :int(x1 * k)] < 128).any(axis=0))[0]
    gaps = np.where(np.diff(cols) > 4 * k)[0]
    left = float(cols[gaps[-1] + 1] if len(gaps) else cols[0]) / k - 0.5
    d0 = 5.6; p.update(box=[left, y0, x1, y1], dest=[d0, d[1], d[2], d[3]], sx=round((d[2] - d0) / (x1 - left), 5), mask_margin=0)
    print("row dendrogram from source x", left)

def main():
    pin, rects, overlay, pout = sys.argv[1:5]; vio = sys.argv[5:7]
    plc = json.load(open(pin)); gen = json.load(open(rects))
    if "_bands" not in plc: sys.exit("STOP: no _bands in " + pin + " (cluster bands not measured)")
    m = media(MM3); kx, ky = (m[2] - m[0]) / W, (m[3] - m[1]) / H
    out = {}
    for k, v in gen.items():                       # 1. generic reference crops (first)
        if k.startswith("_"): continue
        x0, y0, x1, y1 = v["rect"]
        out[k] = {"pdf": MM3, "box": [x0 * kx, y0 * ky, x1 * kx, y1 * ky], "dest": [x0, y0, x1, y1], "sx": round(1 / kx, 6),
                  "sy": round(1 / ky, 6), "mask_margin": 0, "note": "published hand-made element (cluster-independent): " + v["note"]}
    for k, v in plc.items():                       # 2. the version's pieces and metadata, without the C1..C8 text labels
        if k != "_labels" and not k.startswith("vio_"): out[k] = v
    unclip_row_dendrogram(out, os.path.join(os.path.dirname(overlay), "fig4_heatmap_optionB_greys.pdf"))
    if vio and os.path.exists(vio[0]):             # 3. violin slices (one per cluster) in the right column
        cnt = [l.split("\t") for l in open(vio[1]).read().split("\n")[1:] if l.strip()]
        cl = [int(a) for a, b in cnt if int(b) >= 12]
        rows, h = violin_rows(vio[0], len(cl)); bx0, bx1 = violin_xrange(vio[0], rows, h)
        X = 436.0; S = min(0.67, (W - 0.4 - X) / (bx1 - bx0)); S = round(S, 4); hh = h * S; top_lim, bot_lim = 76.3, 437.5
        bands = plc["_bands"]; want = [(bands[c - 1][0] + bands[c - 1][1]) / 2 - hh / 2 for c in cl]
        tops = []
        for w in want: tops.append(max(w, top_lim, (tops[-1] + hh + 1) if tops else top_lim))
        for i in range(len(tops) - 1, -1, -1):     # push back up if the column overflows
            lim = bot_lim - hh if i == len(tops) - 1 else tops[i + 1] - hh - 1
            tops[i] = min(tops[i], lim)
        if tops[0] < top_lim - 0.01: sys.exit("STOP: violin slices do not fit in the column")
        for c, r, t in zip(cl, rows, tops):
            out[f"vio_C{c}"] = {"pdf": vio[0], "box": [bx0, r - h / 2, bx1, r + h / 2], "dest": [X, round(t, 3), round(X + (bx1 - bx0) * S, 3), round(t + hh, 3)],
                                "sx": S, "sy": S, "note": f"violin row of cluster {c} (strip label located), fitted to the column"}
        out["vio_axis"] = {"pdf": vio[0], "box": [bx0, 393, bx1, 401.6], "dest": [X, 438.2, round(X + (bx1 - bx0) * S, 3), round(438.2 + 8.6 * S, 3)], "sx": S, "sy": S, "note": "tick labels, as v1"}
        out["_vio_slots"] = [{"cluster": c, "top": round(t, 3), "bottom": round(t + hh, 3)} for c, t in zip(cl, tops)]
    out["annotation_overlay"] = {"pdf": overlay, "box": [0, 0, W, H], "dest": [0, 0, W, H], "sx": 1, "sy": 1, "mask_margin": 0,
        "note": "data-dependent marks of this version (fig5_annotation_overlay.R); transparent background, drawn last"}
    json.dump(out, open(pout, "w"), indent=1); print("annotated placements:", pout, "| generic crops", sum(not k.startswith("_") for k in gen))

if __name__ == "__main__":
    main()
