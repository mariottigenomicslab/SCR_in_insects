#!/usr/bin/env bash
# =============================================================================
# Unpack the ready-made computed inputs (1_input_data/computed/*.tar.gz) into 1_input_data/computed_unpacked/ and
# check every file against 1_input_data/CONTENTS.md5. Called automatically by config/paths.sh and config/paths.R the
# first time an input is needed; safe to run by hand.
#
# Usage (from SCR_insects_paper/):  bash 1_input_data/unpack_computed_inputs.sh
# Time ~1 min; ~1.1 GB on disk. Does nothing if already unpacked and checked (marker file .unpacked_ok).
# To rebuild an input yourself instead, see 1_input_data/generators/README.md.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
C=computed; U=computed_unpacked
if [ -e "$U/.unpacked_ok" ]; then          # unpacked before: only add archives that are new since then
  for a in "$C"/*.tar.gz; do
    [ -e "$a" ] || break; g=$(basename "$a" .tar.gz); [ -d "$U/$g" ] && continue
    echo "[$(date +%T)] adding $g" >&2; ( cd "$C" && grep " $g.tar.gz\$" ARCHIVES.md5 | md5sum --quiet -c - ) >&2
    N="$U/.adding_$g"; [ ! -e "$N" ] || { echo "STOP: 1_input_data/$N is left from an interrupted run: remove it by hand and rerun" >&2; exit 1; }
    mkdir "$N"; tar -xzf "$a" -C "$N"; ( cd "$N" && grep "  $g/" ../../CONTENTS.md5 | md5sum --quiet -c - ) >&2
    mv "$N/$g" "$U/$g"; rmdir "$N"              # moved into place only after the check
  done
  exit 0
fi
[ -s "$C/ARCHIVES.md5" ] || { echo "STOP: $C/ is missing: download the computed inputs (see 1_input_data/README.md)" >&2; exit 1; }
[ -e "$U" ] && { echo "STOP: $U exists but was not checked completely (interrupted?): remove it by hand and rerun" >&2; exit 1; }
echo "[$(date +%T)] checking the archives" >&2
( cd "$C" && md5sum --quiet -c ARCHIVES.md5 ) >&2
mkdir -p "$U"
awk '{print $2}' "$C/ARCHIVES.md5" | while read -r a; do tar -xzf "$C/$a" -C "$U"; done
echo "[$(date +%T)] checking $(wc -l < CONTENTS.md5) unpacked files" >&2
( cd "$U" && md5sum --quiet -c ../CONTENTS.md5 ) >&2
touch "$U/.unpacked_ok"
echo "[$(date +%T)] computed inputs ready in 1_input_data/$U/" >&2
