"""Figure 5 (bioRxiv v1; revision Fig. 4) in the published layout.

Reference = the final Illustrator composite docs/manuscript/figures_original/fig4_MM.3.pdf (vector, user-supplied 2026-12-03;
same artboard as the bioRxiv v1 p. 22 image, 482.25 x 458.37 pt, which remains available with FIG5_BASE=raster). The published figure = the script panels scaled in
Illustrator (heatmap and violins 67.0 %, tracks 50.2 %; measured by fig5_register.py, NCC 0.90-0.98 for the main pieces)
plus hand-made elements: legends, track headers, grey cluster bars with circled numbers, the red interpretation inset,
the curated GO terms, gene names coloured by screening outcome, hand-placed track summary labels (OQ60).

Method: the reference image is the base layer; every piece in the placements file is masked out of it (white) and redrawn
as VECTOR from this version's panel PDF at the measured position/scale, clipped to its box. Composition is one PostScript
program run through Ghostscript (pdfwrite): each panel is converted to EPS (eps2write) and placed inside save/restore with
an explicit clip (a clip set before a PDF page is reset by the PDF interpreter; EPS embedding is not).
Hand-made elements stay from the reference image; for versions other than bioRxiv v1 the data-dependent ones (cluster
bars/numbers, interpretation inset, GO terms, gene-name colours, track summary labels) must be reviewed by the authors.

Placements entries may carry "erase" (source-space rects blanked after the piece; stray script output absent from the
published figure) and "mask_margin" (default 0.4 pt); the "_reference_keep" entry lists figure-pt rects redrawn from the
reference image on top of everything (hand-made marks that overlap a piece's box). Every hand-set value has a "note".

Usage: python -I fig5_reference_layout.py <placements.json> <panel_map.json|-> <out.pdf>
  panel_map: {"<pdf path in placements>": "<same panel of this version>"}; "-" = the placements' own PDFs (v1)."""
import json, os, subprocess, sys, tempfile

BIORXIV = os.path.join(os.environ.get("SCR_WP", "."), "docs/manuscript/2026.06.10.731275v1.full.pdf"); PAGE = 22
MM3 = os.path.join(os.environ.get("SCR_WP", "."), "docs/manuscript/figures_original/fig4_MM.3.pdf")   # final Illustrator composite (vector; user-supplied 2026-12-03)
IMG = (58.19291, 312.2015, 482.25, 458.3747)      # image placement on p. 22: x, y (bottom-left, pt), w, h
W, H = IMG[2], IMG[3]
ENV = {**os.environ, "TMPDIR": os.environ.get("TMPDIR", "tmp")}

def run(cmd): subprocess.run(cmd, check=True, env=ENV)

def media(pdf, page=1):                           # exact MediaBox (pdfinfo "Page size" is rounded)
    out = subprocess.run(["pdfinfo", "-box", "-f", str(page), "-l", str(page), pdf], capture_output=True, text=True, check=True).stdout
    for l in out.splitlines():
        if "MediaBox:" in l: return [float(t) for t in l.split("MediaBox:")[1].split()[:4]]

def to_eps(pdf, out, page=1):
    run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=eps2write", f"-dFirstPage={page}", f"-dLastPage={page}", f"-sOutputFile={out}", pdf])

def main():
    plc_file, mapping, out = sys.argv[1:4]
    # Options for versions other than v1 (defaults = v1 behaviour, unchanged):
    #   FIG5_NO_REFERENCE=1  no published image underneath and no hand-made marks on top (they describe the v1 clusters)
    #   FIG5_BASE=vector (default) | raster  base layer = fig4_MM.3.pdf (vector, output page 720 x 684.46 pt) or the
    #     bioRxiv p. 22 raster (482.25 x 458.37 pt; behaviour before 2026-12-03). Both are the same artboard (2048 x 1947 px
    #     at the same scale, offset 0 px; checked 2026-12-03), so placements stay in bioRxiv-image pt and the whole page is
    #     scaled by kx = 720/482.25, ky = 684.46/458.37 for the vector base.
    #   FIG5_SKIP_PIECES=a,b pieces whose name starts with a listed prefix are left out (e.g. vio_ = violin column)
    noref = os.environ.get("FIG5_NO_REFERENCE") == "1"; skip = [x for x in os.environ.get("FIG5_SKIP_PIECES", "").split(",") if x]
    plc = json.load(open(plc_file)); pieces = {k: v for k, v in plc.items() if not k.startswith("_") and not any(k.startswith(x) for x in skip)}; remap = {} if mapping == "-" else json.load(open(mapping))
    tmp = tempfile.mkdtemp(dir=ENV["TMPDIR"]); eps = {}
    def eps_of(pdf, page=1):
        if (pdf, page) not in eps: eps[(pdf, page)] = os.path.join(tmp, f"e{len(eps)}.eps"); to_eps(pdf, eps[(pdf, page)], page)
        return eps[(pdf, page)]
    def place(e, llx, lly, tx, ty, sx, sy, clip):  # clip = (x, y, w, h) in page pt, PostScript coordinates
        return (f"save /showpage {{}} def newpath {clip[0]:.4f} {clip[1]:.4f} {clip[2]:.4f} {clip[3]:.4f} rectclip "
                f"{tx:.4f} {ty:.4f} translate {sx} {sy} scale {-llx:.4f} {-lly:.4f} translate ({e}) run restore")
    # FIG5_NO_REFERENCE=1 (blank page, versions other than v1): page and output unchanged (482.25 x 458.37 pt), because
    # fig5_cluster_labels.py measures that page in those units
    vector = os.environ.get("FIG5_BASE", "vector") == "vector" and not noref
    keep = [] if noref else plc.get("_reference_keep", {}).get("rects", [])
    if vector:
        # MM.3 has real transparency (opacities 0.23-0.90), which eps2write would rasterise; so the base is not drawn here.
        # The overlay below leaves holes at the _reference_keep rects (even-odd clip: page minus rects; the 12 rects do
        # not overlap) and pdftk puts MM.3 underneath as background: base, holes and all pieces stay vector.
        mm = media(MM3); kx, ky = (mm[2] - mm[0]) / W, (mm[3] - mm[1]) / H
    else:
        kx = ky = 1.0
        mb = None if noref else media(BIORXIV, PAGE)
    # setpagedevice resets the CTM, so the page scale comes after it; all later coordinates are bioRxiv-image pt
    ps = [f"<</PageSize [{W * kx:.4f} {H * ky:.4f}]>> setpagedevice", f"{kx:.6f} {ky:.6f} scale"]
    if vector and keep:
        rp = lambda x, y, w, h: f"{x:.3f} {y:.3f} moveto {w:.3f} 0 rlineto 0 {h:.3f} rlineto {-w:.3f} 0 rlineto closepath"
        ps.append("newpath " + rp(0, 0, W, H) + " " + " ".join(rp(r[0], H - r[3], r[2] - r[0], r[3] - r[1]) for r in keep) + " eoclip newpath")
    if not noref and not vector:                   # 1. base: bioRxiv raster (vector base: added by pdftk at the end)
        ps.append(place(eps_of(BIORXIV, PAGE), mb[0], mb[1], -IMG[0], -IMG[1], 1, 1, (0, 0, W, H)))
    for p in pieces.values():                      # 2. white masks (default 0.4 pt margin; "mask_margin" per piece)
        d = p["dest"]; e = p.get("mask_margin", 0.4)
        ps.append(f"1 setgray {d[0]-e:.3f} {H-d[3]-e:.3f} {d[2]-d[0]+2*e:.3f} {d[3]-d[1]+2*e:.3f} rectfill")
    for l in plc.get("_labels", []):              # 2b. optional text labels (versions other than v1: cluster numbers), drawn
        # before the pieces: text drawn after the placed EPS pieces does not render; labels must lie outside piece boxes
        ps.append(f"0 setgray /Helvetica-Bold findfont {l.get('size', 7)} scalefont setfont {l['x']:.2f} {H - l['y']:.2f} moveto ({l['text']}) show")
    for name, p in pieces.items():                 # 3. pieces: source box (pt, y from top) -> dest box, clipped
        src = remap.get(p["pdf"], p["pdf"]); m = media(src); hs = m[3] - m[1]
        x0, y0, x1, y1 = p["box"]; dx0, dy0, dx1, dy1 = p["dest"]; sx, sy = p["sx"], p["sy"]
        tx = dx0 - x0 * sx; ty = H - dy0 - (hs - y0) * sy
        ps.append(place(eps_of(src), m[0], m[1], tx, ty, sx, sy, (dx0, H - dy1, dx1 - dx0, dy1 - dy0)))
        for e in p.get("erase", []):               # optional: source-space rectangles to blank (documented in the placements)
            ex0, ey0, ex1, ey1 = e
            ps.append(f"1 setgray {dx0 + (ex0 - x0) * sx:.3f} {H - dy0 - (ey1 - y0) * sy:.3f} {(ex1 - ex0) * sx:.3f} {(ey1 - ey0) * sy:.3f} rectfill")
    for r in ([] if vector else keep):             # 4. hand-made marks redrawn from the reference on top (raster base)
        ps.append(place(eps_of(BIORXIV, PAGE), mb[0], mb[1], -IMG[0], -IMG[1], 1, 1, (r[0], H - r[3], r[2] - r[0], r[3] - r[1])))
    ps.append("showpage")
    prog = os.path.join(tmp, "compose.ps"); open(prog, "w").write("%!PS\n" + "\n".join(ps) + "\n")
    ovl = os.path.join(tmp, "overlay.pdf") if (vector and not noref) else out
    run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dNOSAFER", "-sDEVICE=pdfwrite", "-dAutoRotatePages=/None", "-dEmbedAllFonts=true", f"-sOutputFile={ovl}",
         "-c", "<</NeverEmbed [ ]>> setdistillerparams", "-f", prog])
    if ovl != out: run(["pdftk", ovl, "background", MM3, "output", out])   # same page size: no rescaling
    print("wrote", out)

if __name__ == "__main__":
    main()
