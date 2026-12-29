#!/usr/bin/env bash
# Compare two release results folders file by file (read-only).
# Usage: bash compare_results_folders.sh <reference_results> <new_results> <out.tsv>
#   tables/text: byte-identical, else identical after gunzip; PDF: pixel-identical at 100 dpi (page by page);
#   PNG: pixel-identical; logs, sessionInfo, timing files and links are listed as "not compared".
set -uo pipefail
REF=$1; NEW=$2; OUT=$3; T=$(mktemp -d "${TMPDIR:-/tmp}/cmpres.XXXX")
printf "file\tresult\n" > "$OUT"
( cd "$NEW" && find . \( -type f -o -type l \) | sed 's#^\./##' | LC_ALL=C sort ) | while read -r f; do
  a=$REF/$f; b=$NEW/$f
  case "$f" in
    logs/*|*.log|*sessionInfo*|*SUMMARY*.tsv|*/run_inputs/*) r="not compared (log/session/link)";;
    *) if [ ! -e "$a" ]; then r="only in new"
       elif cmp -s "$a" "$b"; then r=IDENTICAL
       elif [[ "$f" == *.gz ]] && cmp -s <(zcat "$a") <(zcat "$b"); then r="IDENTICAL (uncompressed)"
       elif [[ "$f" == *.pdf ]]; then
         rm -f "$T"/*; pdftoppm -r 100 -png "$a" "$T/a" 2>/dev/null; pdftoppm -r 100 -png "$b" "$T/b" 2>/dev/null
         r=PIXEL-IDENTICAL; na=$(ls "$T"/a*.png 2>/dev/null | wc -l); nb=$(ls "$T"/b*.png 2>/dev/null | wc -l)
         [ "$na" = "$nb" ] && [ "$na" -gt 0 ] || r="DIFFERENT (pages $na vs $nb)"
         for p in "$T"/a*.png; do [ "$r" = PIXEL-IDENTICAL ] || break; q=$T/b${p#$T/a}
           px=$(compare -metric AE "$p" "$q" null: 2>&1); [ "$px" = 0 ] || r="DIFFERENT ($px px)"; done
       elif [[ "$f" == *.png ]]; then px=$(compare -metric AE "$a" "$b" null: 2>&1); [ "$px" = 0 ] && r=PIXEL-IDENTICAL || r="DIFFERENT ($px px)"
       elif [[ "$f" == *.rds ]]; then r="DIFFERENT bytes (rds; check content)"
       else r=DIFFERENT; fi;;
  esac
  printf "%s\t%s\n" "$f" "$r" >> "$OUT"
done
( cd "$REF" && find . -type f | sed 's#^\./##' | LC_ALL=C sort ) | while read -r f; do
  case "$f" in _*|logs/*) continue;; esac; [ -e "$NEW/$f" ] || printf "%s\tonly in reference\n" "$f" >> "$OUT"; done
rm -rf "$T"
cut -f2 "$OUT" | tail -n +2 | sed 's/ (.*//' | sort | uniq -c
