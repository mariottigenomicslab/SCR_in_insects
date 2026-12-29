#!/usr/bin/env bash
# =============================================================================
# Collect every figure of the paper, under its number in the paper, into results/7_figures/paper/.
# config/paper_figures.tsv lists, for every paper figure, the file that holds it.
# Usage (from SCR_insects_paper/):  bash 7_figures/collect_paper_figures.sh     (run_all.sh does it last)
# Replaces only folders it made itself (they carry the file .made_by_collect_paper_figures). Exit 1 if a figure is missing.
# The PDFs are cleaned (no page frame, cropped to the figure; needs pdftk, pdftoppm, Pillow).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
[ ! -f config/local.env ] || . config/local.env
. config/results_folder.sh
O=$RES/7_figures/paper; T=$RES/7_figures/static; MARK=.made_by_collect_paper_figures
for d in "$O" "$T"; do
  [ ! -e "$d" ] || [ -e "$d/$MARK" ] || { echo "STOP: $d was not made by this script; rename or remove it first" >&2; exit 1; }; done
rm -rf "$O" "$T"; mkdir -p "$O" "$T"; touch "$O/$MARK" "$T/$MARK"
"$PYTHON" -I 7_figures/static/make_static_pages.py "$T" > /dev/null
n=0; miss=""
while IFS=$'\t' read -r name file _; do
  case $name in \#*|figure) continue;; esac
  case $file in pipeline:*) f=${file#pipeline:};; *) f=$RES/$file;; esac
  if [ -s "$f.pdf" ] || [ -s "$f.png" ]; then
    for e in pdf png; do [ ! -s "$f.$e" ] || cp "$f.$e" "$O/$name.$e"; done; n=$((n + 1))
  else miss="$miss $name"; fi
done < config/paper_figures.tsv
"$PYTHON" -I 7_figures/clean_publication_pdf.py "$O"/*.pdf
echo "collected $n figures -> $O/"
[ -z "$miss" ] || { echo "MISSING (run the step that makes them):$miss" >&2; exit 1; }
