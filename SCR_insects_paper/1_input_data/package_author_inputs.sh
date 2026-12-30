#!/usr/bin/env bash
# =============================================================================
# Builds 1_input_data/source/: a copy of every non-computed input listed in MANIFEST.tsv, in the same folder layout
# as the original analysis folder (data/inputs/..., config/..., docs/manuscript/..., results/versions/...), so that
# WP=1_input_data/source in config/paths.* finds them.
# Used only by the maintainers to assemble the release (needs the original analysis folder at ../..). Readers of the release
# get 1_input_data/source/ from the Zenodo archive instead. Never overwrites an existing file.
# Reads   : MANIFEST.tsv and the listed files of the original analysis folder (read-only)
# Writes  : 1_input_data/source/ (about 330 MB), 1_input_data/source/CHECKSUMS.md5
# Excluded: computed_shipped (come from computed/*.tar.gz), computed_elsewhere (V05-only tables) and the 463 MB
#           fig5_upstream gene-count table (Fig. 5 reads its copy in computed/figure5_inputs.tar.gz).
# Usage (from SCR_insects_paper/):  bash 1_input_data/package_author_inputs.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
SRC=../..; DST=1_input_data/source
awk -F'\t' 'NR>1 && $5!="computed_shipped" && $5!="computed_elsewhere" && $1 !~ /fig5_upstream\// {print $1}' 1_input_data/MANIFEST.tsv |
while read -r p; do
  [ -e "$SRC/$p" ] || { echo "STOP: missing $SRC/$p" >&2; exit 1; }
  if [ -d "$SRC/$p" ]; then mkdir -p "$DST/$p"; cp -rn "$SRC/$p/." "$DST/$p/"   # folder: add missing files only
  elif [ ! -e "$DST/$p" ]; then mkdir -p "$DST/$(dirname "$p")"; cp "$SRC/$p" "$DST/$p"; fi
done
( cd "$DST" && find . -type f ! -name CHECKSUMS.md5 -print0 | sort -z | xargs -0 md5sum > CHECKSUMS.md5 )
echo "done: $(du -sh "$DST" | cut -f1), $(wc -l < "$DST/CHECKSUMS.md5") files"
