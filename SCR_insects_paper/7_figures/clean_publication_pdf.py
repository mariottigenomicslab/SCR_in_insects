#!/usr/bin/env python3
"""Make a figure PDF publication-clean, in place (user request 2026-12-22; layout only, no data change):
  1. remove the orange-red page frame inherited from the old Illustrator "A4 frame" base pages;
  2. drop the Illustrator private data (/PieceInfo), so Illustrator reads the PDF that is shown, not an older copy;
  3. crop the page (MediaBox = CropBox) to the drawn content plus MARGIN pt.
A PNG with the same name next to the PDF is redrawn from the cleaned PDF at its original resolution.
Text, vectors and fonts are not re-encoded. Objects hidden outside the new page stay in the file.

Usage: clean_publication_pdf.py <figure.pdf> [...]      (needs pdftk, pdftoppm, Pillow)
"""
import os, re, shutil, subprocess, sys, tempfile
from PIL import Image, ImageChops

Image.MAX_IMAGE_PIXELS = None          # large pages exceed PIL's default limit

MARGIN, DPI = 2.0, 300
NUM = rb"-?\d*\.?\d+"
# frame = an orange-red (212, 69-71, 0) stroke of a rectangle bigger than 350 x 500 pt
FRAME = re.compile(rb"(0\.83\d* 0\.2[78]\d* 0 RG(?:[^\n]*\n){1,7}?)(" + NUM + rb" " + NUM + rb" (" + NUM + rb") ("
                   + NUM + rb") re\s+S)\b")


def run(*a):
    subprocess.run(a, check=True)


def clean(pdf, tmp):
    unc, mid, out = (os.path.join(tmp, n) for n in ("u.pdf", "m.pdf", "o.pdf"))
    run("pdftk", pdf, "output", unc, "uncompress")
    d = open(unc, "rb").read()
    n_frame = 0

    def blank(m):
        nonlocal n_frame
        if abs(float(m.group(3))) < 350 or abs(float(m.group(4))) < 500:
            return m.group(0)
        n_frame += 1
        return m.group(1) + b" " * len(m.group(2))   # same length: stream /Length stays valid

    d = FRAME.sub(blank, d)
    d = d.replace(b"/PieceInfo", b"/PieceInfX")
    open(mid, "wb").write(d)

    # ink box of the frameless page
    run("pdftoppm", "-r", str(DPI), "-cropbox", "-png", "-singlefile", mid, os.path.join(tmp, "page"))
    im = Image.open(os.path.join(tmp, "page.png")).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, (255, 255, 255))).convert("L").point(
        lambda v: 255 if v > 3 else 0).getbbox()
    if box is None:
        sys.exit("empty page: " + pdf)

    pages = [m for m in re.finditer(rb"(?ms)^\d+ 0 obj\s*<<.*?^endobj", d) if re.search(rb"/Type\s*/Page\b", m.group(0))]
    if len(pages) != 1:
        sys.exit("expected one page: " + pdf)
    obj = pages[0].group(0)
    info = subprocess.run(["pdfinfo", "-box", mid], capture_output=True, text=True, check=True).stdout
    x0, y0, x1, y1 = map(float, re.search(r"CropBox:\s+(.*)", info).group(1).split())
    if re.search(r"Page rot:\s+[1-9]", info):
        sys.exit("rotated page: " + pdf)
    s = 72.0 / DPI
    new = (max(x0, x0 + box[0] * s - MARGIN), max(y0, y1 - box[3] * s - MARGIN),
           min(x1, x0 + box[2] * s + MARGIN), min(y1, y1 - box[1] * s + MARGIN))
    rect = ("[%.3f %.3f %.3f %.3f]" % new).encode()
    body = re.sub(rb"/(?:Media|Crop|Trim|Bleed|Art)Box\s*\[[^\]]*\]\s*", b"", obj)
    body = re.sub(rb"/Type\s*/Page\b", lambda m: m.group(0) + b"\n/MediaBox " + rect + b"\n/CropBox " + rect, body, count=1)
    open(mid, "wb").write(d[:pages[0].start()] + body + d[pages[0].end():])
    run("pdftk", mid, "output", out, "compress")     # pdftk rebuilds the xref table
    shutil.move(out, pdf)          # not os.replace: the temporary folder may be on another disk
    print("%s: frame removed x%d; page %.0f x %.0f -> %.0f x %.0f pt"
          % (os.path.basename(pdf), n_frame, x1 - x0, y1 - y0, new[2] - new[0], new[3] - new[1]))


def pdf_width(pdf):
    info = subprocess.run(["pdfinfo", pdf], capture_output=True, text=True, check=True).stdout
    return float(re.search(r"Page size:\s+([\d.]+)", info).group(1))


for f in sys.argv[1:]:
    png = f[:-4] + ".png"
    dpi = None
    if os.path.exists(png):
        with Image.open(png) as im:
            dpi = round(im.width * 72 / pdf_width(f))
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as t:
        clean(f, t)
    if dpi:
        run("pdftoppm", "-r", str(dpi), "-cropbox", "-png", "-singlefile", f, png[:-4])
