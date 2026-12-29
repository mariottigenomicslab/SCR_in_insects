#!/usr/bin/env python3
"""Crop boxes of the Fig. 5 heatmap pieces for a version whose heatmap PDF is laid out differently from v1's.

The v1 page cuts four pieces out of the heatmap PDF with fixed boxes (config/figure5_layout/placements_v1.json):
hm_coltop (column dendrogram + sample bars), hm_matrix, hm_nuclease, hm_rowdend. Another version's heatmap has the
same components but the matrix body can sit elsewhere on the R page (e.g. centred when there are no GO text boxes),
so v1's boxes would cut off sample columns. This script finds the matrix body in both PDFs (bounding box of the
light-blue 'Exp+SCR-' cells, #85c0fa) and maps each v1 box onto the target:
  matrix, coltop, nuclease: x mapped linearly from the v1 body to the target body;
  matrix, rowdend:          y mapped linearly from the v1 body to the target body;
  coltop, nuclease:         y shifted with the body top (annotation heights are fixed in the R script);
  rowdend:                  x shifted with the body left edge.
Destinations on the page are unchanged.
Usage: fig5_heatmap_boxes.py <target_heatmap.pdf> <placements_in.json> <placements_out.json>
"""
import json, os, subprocess, sys, tempfile
from PIL import Image

R = 4  # pixels per pt
BLUE = (0x85, 0xC0, 0xFA)


def body(pdf):
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        subprocess.run(["pdftoppm", "-r", str(72 * R), "-singlefile", "-png", pdf, f"{d}/p"], check=True)
        im = Image.open(f"{d}/p.png").convert("RGB")
    w, h = im.size
    px = im.load()
    cols, rows = [0] * w, [0] * h
    for y in range(h):
        for x in range(w):
            p = px[x, y]
            if abs(p[0] - BLUE[0]) < 8 and abs(p[1] - BLUE[1]) < 8 and abs(p[2] - BLUE[2]) < 8:
                cols[x] += 1
                rows[y] += 1
    t = 100  # the legend key (a few pt square) stays below this; body rows/columns are far above it
    xs = [i for i, c in enumerate(cols) if c > t]
    ys = [i for i, c in enumerate(rows) if c > t]
    return xs[0] / R, ys[0] / R, (xs[-1] + 1) / R, (ys[-1] + 1) / R


# matrix body (pt) of the v1 heatmap that placements_v1.json cuts its boxes from (measured once with body())
V1_BODY = (176.0, 97.25, 450.25, 636.25)


def main(pdf, src, out):
    a, b = V1_BODY, body(pdf)
    sx = (b[2] - b[0]) / (a[2] - a[0])
    sy = (b[3] - b[1]) / (a[3] - a[1])
    mx = lambda x: round(b[0] + (x - a[0]) * sx, 2)
    my = lambda y: round(b[1] + (y - a[1]) * sy, 2)
    dy = b[1] - a[1]
    dx = b[0] - a[0]
    d = json.load(open(src))
    for k, v in d.items():
        if not k.startswith("hm_"):
            continue
        x0, y0, x1, y1 = v["box"]
        if k == "hm_rowdend":
            nb = [round(x0 + dx, 2), my(y0), round(x1 + dx, 2), my(y1)]
        elif k == "hm_matrix":
            nb = [mx(x0), my(y0), mx(x1), my(y1)]
        else:  # hm_coltop, hm_nuclease
            nb = [mx(x0), round(y0 + dy, 2), mx(x1), round(y1 + dy, 2)]
        v["box_v1"] = v["box"]
        v["box"] = nb
    json.dump(d, open(out, "w"), indent=1)
    print("heatmap body (pt) v1:", [round(z, 2) for z in a], " this version:", [round(z, 2) for z in b],
          f" scale x {sx:.4f} y {sy:.4f}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
