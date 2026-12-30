#!/usr/bin/env bash
# Paste the legend box of a reference page (vector) onto the blank top band of a rendered S16 page.
# Category: figure finishing for any analysis version (copy of the authors' reference legend; no data change).
# Route (vector throughout, no raster): pdftocairo -svg for both PDFs -> legend SVG nested into the page SVG with
#   prefixed IDs -> inkscape export to PDF. Ghostscript's PostScript route was blocked by its safe mode, so it is not used.
# Usage: bash 7_figures/supplementary/paste_reference_legend.sh <S16.pdf> <legend_crop.pdf> <out.pdf> <fig_left_pt> <fig_right_pt>
#   fig_left_pt / fig_right_pt: horizontal ink extent of the figure (measured at 300 dpi; S16 V06 r11: 27.4 and 923.0).
#   The legend box is scaled so its border spans exactly that extent (box inside the crop measured at 1.6 .. 868.5 pt).
#   <legend_crop.pdf>  the legend box cut from the reference page (871 x 46 pt; see the crop step below)
#   Legend top is 6 pt below the top edge. <out.pdf> must not exist.
# Crop step (once per reference): gs -sDEVICE=pdfwrite -dFIXEDMEDIA -dDEVICEWIDTHPOINTS=871 -dDEVICEHEIGHTPOINTS=46 \
#   -c "<< /PageOffset [-40.5 -693.5] >> setpagedevice" -f <reference.pdf>   (legend box at top of 945 x 739 pt page)
set -euo pipefail
S16=$1; LEG=$2; OUT=$3; FL=${4:?fig_left_pt}; FR=${5:?fig_right_pt}
[ -e "$OUT" ] && { echo "exists, refusing to overwrite: $OUT" >&2; exit 1; }
W=$(mktemp -d "$(dirname "$OUT")/.paste.XXXX")
pdftocairo -svg "$S16" "$W/page.svg"
pdftocairo -svg "$LEG" "$W/legend.svg"
"${PYTHON:-python3}" - "$W" "$FL" "$FR" <<'PYEOF'
import re, sys
W = sys.argv[1]
page = open(f"{W}/page.svg", encoding="utf-8").read()
leg = open(f"{W}/legend.svg", encoding="utf-8").read()
inner = leg[leg.index(">", leg.index("<svg")) + 1: leg.rindex("</svg>")]
for i in sorted(set(re.findall(r'id="([^"]+)"', inner)), key=len, reverse=True):
    inner = inner.replace(f'id="{i}"', f'id="leg_{i}"').replace(f'url(#{i})', f'url(#leg_{i})').replace(f'href="#{i}"', f'href="#leg_{i}"')
m = re.search(r'width="([\d.]+)pt" height="([\d.]+)pt" viewBox="0 0 ([\d.]+) ([\d.]+)"', page)
pw, ph = float(m.group(3)), float(m.group(4))
page = page.replace(m.group(0), f'width="{pw}pt" height="{ph}pt" viewBox="0 0 {pw} {ph}"', 1)
lw = float(re.search(r'width="([\d.]+)pt"', leg).group(1))
BOX_L, BOX_R = 1.6, 868.5            # legend box border, inside the 871 pt crop
FL, FR = float(sys.argv[2]), float(sys.argv[3])
s = (FR - FL) / (BOX_R - BOX_L)      # scale so the box spans the figure
x, y = FL - s * BOX_L, 6
out = page.replace("</svg>", f'\n<g id="reference_legend" transform="translate({x},{y}) scale({s})">\n{inner}\n</g>\n</svg>')
open(f"{W}/composed.svg", "w", encoding="utf-8").write(out)
PYEOF
if inkscape --version 2>/dev/null | grep -q '^Inkscape 0'; then inkscape --export-pdf="$OUT" "$W/composed.svg" >/dev/null 2>&1   # Inkscape 0.92
else inkscape --export-type=pdf --export-filename="$OUT" "$W/composed.svg" >/dev/null 2>&1; fi                                 # Inkscape 1.x
[ -s "$OUT" ] || { echo "inkscape did not write $OUT" >&2; exit 1; }
rm -rf "$W"
echo "written $OUT"
