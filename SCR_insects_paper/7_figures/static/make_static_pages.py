#!/usr/bin/env python3
"""Wrap each static figure image into a one-page PDF (JPEG bytes passed through unchanged) and a PNG preview.
Usage: make_static_pages.py <outdir> [name ...]   (default: every figure in this folder; never overwrites)."""
import glob, io, os, sys, zlib
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
WIDTH_PT = 468.0  # 6.5 in text width
# Region of the image that the published page shows (pixels: x0, y0 from top, x1, y1). S34: media-1.pdf p.22 places the
# full 1326 x 2048 image (an A4 template with an orange frame) but clips it to x 98-1182, y 0-470: the three cytometry
# panels under the frame's top rule. Applied as a PDF clip, so the JPEG bytes stay unchanged (2026-12-07).
# y0 = 6 (2026-12-11, release audit R-21): rows 0-4 are the orange top rule of the template frame, cut off here.
CROP = {"S34": (98, 6, 1182, 470)}


def write_pdf(src, out, crop=None):
    im = Image.open(src)
    w, h = im.size
    x0, y0, x1, y1 = crop or (0, 0, w, h)
    if src.endswith(".jpg"):
        data, filt = open(src, "rb").read(), "DCTDecode"
        space = {"L": "DeviceGray", "RGB": "DeviceRGB"}[im.mode]
    else:
        data, filt, space = zlib.compress(im.convert("RGB").tobytes(), 9), "FlateDecode", "DeviceRGB"
    s = WIDTH_PT / (x1 - x0)                      # pt per pixel
    ph = s * (y1 - y0)                            # page height = visible region only
    content = f"q {s * w:.4f} 0 0 {s * h:.4f} {-s * x0:.4f} {-s * (h - y1):.4f} cm /I Do Q".encode()
    objs = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {WIDTH_PT:.2f} {ph:.2f}] /Resources << /XObject << /I 4 0 R >> >> /Contents 5 0 R >>".encode(),
        f"<< /Type /XObject /Subtype /Image /Width {w} /Height {h} /ColorSpace /{space} /BitsPerComponent 8 /Filter /{filt} /Length {len(data)} >>\nstream\n".encode() + data + b"\nendstream",
        f"<< /Length {len(content)} >>\nstream\n".encode() + content + b"\nendstream",
    ]
    buf = io.BytesIO()
    buf.write(b"%PDF-1.5\n")
    pos = []
    for i, o in enumerate(objs, 1):
        pos.append(buf.tell())
        buf.write(f"{i} 0 obj\n".encode() + o + b"\nendobj\n")
    x = buf.tell()
    buf.write(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode())
    buf.write("".join(f"{p:010d} 00000 n \n" for p in pos).encode())
    buf.write(f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{x}\n%%EOF\n".encode())
    with open(out, "xb") as f:
        f.write(buf.getvalue())


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    outdir, names = sys.argv[1], sys.argv[2:]
    os.makedirs(outdir, exist_ok=True)
    for src in sorted(glob.glob(os.path.join(HERE, "S*.jpg")) + glob.glob(os.path.join(HERE, "S*.png"))):
        n = os.path.splitext(os.path.basename(src))[0]
        if names and n not in names:
            continue
        write_pdf(src, os.path.join(outdir, n + ".pdf"), CROP.get(n))
        im = Image.open(src).convert("RGB")
        (im.crop(CROP[n]) if n in CROP else im).save(os.path.join(outdir, n + ".png"))
        print(n)
