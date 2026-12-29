#!/usr/bin/env bash
# Compare two folders of one step: tables byte-identical (gz: unpacked content), PDF pages pixel-identical (72 dpi).
# Usage: compare_pairs.sh <step label> <reference folder> <release folder> <report.tsv (appended)> [file name filter]
# Release PDFs/tables may carry another tag in the name: pairs are matched by name, with "V06_unique_without_Chen" = "paper".
set -uo pipefail
step=$1 ref=$2 new=$3 rep=$4 filt=${5:-.}
tmp=$(mktemp -d); n=0; ok=0
pix() { pdftoppm -r 72 -png "$1" "$tmp/$2" && cat "$tmp/$2"*.png | md5sum; rm -f "$tmp/$2"*.png; }
while IFS= read -r f; do
  g=$new/${f//V06_unique_without_Chen/paper}; [ -e "$g" ] || g=$new/$f
  if [ ! -e "$g" ]; then r=MISSING
  else case $f in
    *.pdf) [ "$(pix "$ref/$f" a)" = "$(pix "$g" b)" ] && r=pixel-identical || r=DIFFERENT ;;
    *.gz)  cmp -s <(zcat "$ref/$f") <(zcat "$g") && r=identical || r=DIFFERENT ;;
    *)     cmp -s "$ref/$f" "$g" && r=identical || r=DIFFERENT ;;
  esac; fi
  n=$((n+1)); case $r in *identical) ok=$((ok+1));; esac
  printf "%s\t%s\t%s\n" "$step" "$f" "$r" >> "$rep"
done < <(cd "$ref" && ls | grep -E "\.(tsv|tsv\.gz|csv|pdf)$" | grep -E "$filt")
rmdir "$tmp"; echo "$step: $ok/$n identical"
