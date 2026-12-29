#!/usr/bin/env bash
# =============================================================================
# Get the input data of SCR_insects_paper/ and put every file in its place, with checksum control.
#
#   bash download_data.sh                 download from Zenodo
#   bash download_data.sh --from <folder> use files you already have (downloaded by hand)
#   bash download_data.sh --check         only check what is in place; writes nothing
#
# Files and MD5 checksums: SCR_insects_paper/1_input_data/BUNDLES.md5 (13 files, about 0.7 GB). Free space needed: 1 GB
# for the data, 1.5 GB more for the first run and up to 1.5 GB for the results. Nothing is deleted or overwritten. Files that are already in place and correct are skipped,
# so you can run the script again after an interruption.
# =============================================================================
set -euo pipefail
ZENODO_RECORD=25559985             # https://doi.org/10.5281/zenodo.25559985

stop() { echo "STOP: $*" >&2; exit 1; }
cd "$(dirname "$0")/SCR_insects_paper/1_input_data" 2>/dev/null || stop "folder SCR_insects_paper/1_input_data not found next to this script"
LIST=BUNDLES.md5; AUTHOR=author_inputs_source.tar.gz
[ -s "$LIST" ] || stop "1_input_data/$LIST is missing; get the code again"
if command -v md5sum >/dev/null 2>&1; then md5() { md5sum "$1" | cut -d' ' -f1; }
elif command -v md5 >/dev/null 2>&1; then md5() { command md5 -q "$1"; }
else stop "no md5sum or md5 program found"; fi

MODE=download; FROM=
case ${1:-} in
  "") ;;
  --check) MODE=check ;;
  --from) [ -n "${2:-}" ] || stop "--from needs a folder"
          FROM=$(cd "$OLDPWD" && cd "$2" 2>/dev/null && pwd) || stop "folder not found: $2"; MODE=local ;;
  *) stop "unknown option '$1' (use --from <folder> or --check)" ;;
esac
if [ $MODE = download ]; then
  case $ZENODO_RECORD in *PENDING*|"") stop "the data have no public Zenodo record yet (ZENODO_RECORD is not set).
  If the authors gave you the files, use: bash download_data.sh --from <folder with the files>" ;; esac
  command -v curl >/dev/null 2>&1 || stop "the program curl is needed for the download"
fi

# check_source <folder>: every file of the author inputs against its own checksum list
check_source() {
  local d=$1 h f bad=0 n=0
  [ -s "$d/CHECKSUMS.md5" ] || { echo "  $d/CHECKSUMS.md5 is missing" >&2; return 1; }
  while read -r h f; do n=$((n + 1))
    if [ ! -f "$d/$f" ]; then echo "  missing: $d/$f" >&2; bad=$((bad + 1))
    elif [ "$(md5 "$d/$f")" != "$h" ]; then echo "  changed: $d/$f" >&2; bad=$((bad + 1)); fi
  done < "$d/CHECKSUMS.md5"
  echo "  author inputs: $((n - bad)) of $n files correct"; [ $bad = 0 ]
}

# get <name> <md5> <target>: copy or download to <target>.part, check, then rename
get() {
  local n=$1 h=$2 t=$3
  [ ! -e "$t.part" ] || stop "1_input_data/$t.part is left from an interrupted run; remove it and start again"
  if [ $MODE = local ]; then [ -f "$FROM/$n" ] || stop "$n is not in $FROM"; cp "$FROM/$n" "$t.part"
  else curl -fL --retry 3 -o "$t.part" "https://zenodo.org/records/$ZENODO_RECORD/files/$n?download=1" ||
    { rm -f "$t.part"; stop "download of $n failed"; }; fi
  if [ "$(md5 "$t.part")" != "$h" ]; then rm -f "$t.part"; stop "$n has a wrong checksum (incomplete or different version). Get this file again"; fi
  mv "$t.part" "$t"; echo "  $n: OK"
}

bad=0
[ $MODE = check ] || mkdir -p computed
while read -r h n; do
  [ "$n" != "$AUTHOR" ] || continue
  if [ -e "computed/$n" ]; then
    if [ "$(md5 "computed/$n")" = "$h" ]; then echo "  $n: already in place"; continue; fi
    [ $MODE = check ] || stop "1_input_data/computed/$n is there but has a wrong checksum. Rename or remove it, then start again"
    echo "  $n: WRONG CHECKSUM" >&2; bad=1; continue
  fi
  if [ $MODE = check ]; then echo "  $n: MISSING" >&2; bad=1; else get "$n" "$h" "computed/$n"; fi
done < "$LIST"

if [ -e source ]; then
  check_source source || { [ $MODE = check ] || stop "1_input_data/source/ is incomplete or changed. Rename or remove it, then start again"; bad=1; }
elif [ $MODE = check ]; then echo "  source/ (author inputs): MISSING" >&2; bad=1
else
  h=$(awk -v n="$AUTHOR" '$2 == n {print $1}' "$LIST")
  [ ! -e source.new ] || stop "1_input_data/source.new is left from an interrupted run; remove it and start again"
  mkdir source.new; get "$AUTHOR" "$h" "source.new/$AUTHOR"
  if tar -tzf "source.new/$AUTHOR" | grep -qvE '^source(/|$)' || tar -tzf "source.new/$AUTHOR" | grep -qE '(^|/)\.\.(/|$)'; then
    stop "unexpected file paths in $AUTHOR"; fi
  tar -xzf "source.new/$AUTHOR" -C source.new
  check_source source.new/source || stop "the unpacked author inputs are not correct (left in 1_input_data/source.new)"
  mv source.new/source source; rm "source.new/$AUTHOR"; rmdir source.new
fi
[ $bad = 0 ] || stop "some data are missing or wrong (see above)"
echo "All input data are in place. Next: cd SCR_insects_paper && bash run_all.sh 4"
