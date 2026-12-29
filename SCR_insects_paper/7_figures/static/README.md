# Static supplementary figures (not computed from data)

Each file is the image embedded in the authors' published Supplementary Information (bioRxiv v1,
`media-1.pdf`), extracted without re-encoding (`pdfimages -all`), without the caption or any page content.

| File | Figure | Page of media-1.pdf | Content |
|---|---|---|---|
| S33.jpg | S33 | 20 | pilot reporter experiment, western blot, cytometry (panel B shows v1 Ribo-seq profiles) |
| S14.png | S14 | 21 | plasmid map of the library backbone |
| S34.jpg | S34 | 22 | cytometry profiles of the screen (the page shows only x 98-1182, y 0-470 px of this A4-template image; `make_static_pages.py` applies the same crop) |
| S15.png | S15 | 24 (second image) | plasmid map of the luciferase plasmid |
| S51.jpg | S51 | 38 | RNAfold structures of screened elements, as published (author decision 2026-12-07) |
| S16.png | S16 | 41 (second figure) | page crop of the published figure (no separate image in the PDF) |
| western_blot_Rluc.png, western_blot_GFP.png | Fig. 6 D | authors' blot file (images 0 and 1) | western blot of S2 cells (Rluc, GFP), extracted with `pdfimages -png`, original pixels |
| S01_scheme/ | S1 | 1 | corrected scheme (hand-made SVG, with its PDF and PNG; replaces the v1 image). Not wrapped by `make_static_pages.py`: use the PDF directly |

`bases/Figure{1-4}_base.pdf`: the static parts of the authors' main-figure pages (schemes, panel letters, frames,
axes, legends), made once from the Illustrator pages by deleting every object inside the regions that the layout
scripts redraw (all text converted to shapes). Bases 1, 2 and 4 (2026-12-07) keep the thin straight axis lines inside
those regions (maintainer tool `make_clean_base.py` with `KEEP_AXES=1`, regions in the working project's
`config/clean_base_regions/`); with them the layout scripts reproduce the accepted Figures 1, 2 and 4 pixel for pixel. Figure 3 is the complete page: its panels show fixed experimental data,
and no tier digit differs in this analysis. Figure 4 panels E and F are carried over from the published page.

Checksums: `CHECKSUMS.md5` (here and in `bases/`). Build the PDF + PNG pages: `python3 -I make_static_pages.py <outdir>`.

**Reuse:** the figure images in this folder are the authors' own figures, included only as a reference for the page
layout. No reuse licence is given for them: the MIT licence of the code does not cover these images.
