#!/usr/bin/env bash
# Release consistency check (read-only: writes nothing). Prints only problems, then a summary.
#   bash release/verification/check_release.sh [release_dir]
# Checks:
#   A. every script a runner (run_all.sh, */run*.sh, */*/run*.sh) calls exists
#   B. every script named in PAPER_MAP.tsv (column script_in_release) exists
#   C. absolute paths to the author's machines: ERROR in code, WARN in comments
#   D. stray files (Rplots.pdf, .Rhistory, editor backups, __pycache__, .DS_Store)
#   E. large files (> 50 MB) outside results/ that git does not ignore
#   F. scripts in step folders that no runner or notebook mentions (INFO: orphan candidates)
# Exit code 1 if any ERROR.
set -uo pipefail
REL=${1:-"$(cd "$(dirname "$0")/../SCR_insects_paper" && pwd)"}
cd "$REL" || exit 2
nerr=0; nwarn=0; ninfo=0; nok=0
err()  { echo "ERROR  $*"; nerr=$((nerr+1)); }
warn() { echo "WARN   $*"; nwarn=$((nwarn+1)); }
info() { echo "INFO   $*"; ninfo=$((ninfo+1)); }
EXT='(R|Rmd|sh|py)'
STEPDIRS='1_input_data 2_riboseq_processing 3_readthrough_prediction 4_readthrough_score 5_experiments 6_robustness_analyses 7_figures 8_tables config'

# ---- A. scripts called by runners ------------------------------------------
runners=$(ls run_all.sh */run*.sh */*/run*.sh 2>/dev/null)
for r in $runners; do
  rdir=$(dirname "$r")
  # loop lists like: for s in 0_a 1_b; do ... $s.R
  loopnames=$(grep -oE 'for [a-z]+ in [^;]+;' "$r" | sed -E 's/for [a-z]+ in //; s/;$//')
  while read -r tok; do
    [ -z "$tok" ] && continue
    if [[ "$tok" == *'$'* ]]; then
      base=${tok##*/}
      if [[ "$base" == *'$'* ]]; then                 # dynamic name: expand loop list if any
        ext=${base##*.}; dir=${tok%/*}; [[ "$dir" == *'$'* || "$dir" == "$tok" ]] && dir=$rdir
        [ -z "$loopnames" ] && { warn "A $r: cannot resolve dynamic name $tok"; continue; }
        for n in $loopnames; do
          if [ -e "$dir/$n.$ext" ]; then nok=$((nok+1)); else err "A $r calls missing $dir/$n.$ext"; fi
        done
        continue
      fi
      cand="$rdir/${tok#*/}"                          # keep subfolders after the leading $VAR/
    elif [[ "$tok" == */* ]]; then cand="$tok"; else cand="$rdir/$tok"; fi
    if [ -e "$cand" ] || [ -e "$tok" ]; then nok=$((nok+1)); else err "A $r calls missing script: $tok"; fi
  done < <(grep -vE '^\s*#' "$r" | grep -oE "[A-Za-z0-9_\${}./-]+\.$EXT\b" | sort -u)
done

# ---- B. PAPER_MAP.tsv ---------------------------------------------------------
if [ -f PAPER_MAP.tsv ]; then
  col=$(head -1 PAPER_MAP.tsv | tr '\t' '\n' | grep -nx 'script_in_release' | cut -d: -f1)
  fcol=$(head -1 PAPER_MAP.tsv | tr '\t' '\n' | grep -nx 'release_folder' | cut -d: -f1)
  while IFS=$'\t' read -r item folder scripts; do
    [ -d "$folder" ] || err "B PAPER_MAP '$item': release_folder '$folder' missing"
    for s in $(grep -oE "[A-Za-z0-9_.*/-]+\.$EXT\b" <<<"$scripts"); do    # '*' = glob (e.g. *_page.R)
      if compgen -G "$s" >/dev/null || compgen -G "$folder/$s" >/dev/null || compgen -G "$folder/*/$s" >/dev/null; then nok=$((nok+1))
      else err "B PAPER_MAP '$item': script '$s' not found (looked in . and $folder)"; fi
    done
  done < <(tail -n +2 PAPER_MAP.tsv | awk -F'\t' -v a="${col:-4}" -v f="${fcol:-3}" '{print $1"\t"$f"\t"$a}')
else err "B PAPER_MAP.tsv missing"; fi

# ---- C. absolute paths --------------------------------------------------------
PAT='/home/anandia|/ArcadiaNFS|/Paella|/Sushi|/projects/readthrough_insects'
while IFS=: read -r f ln text; do
  if grep -qE '^\s*#' <<<"$text"; then warn "C $f:$ln absolute path in a comment"
  else err "C $f:$ln absolute path in code: $(cut -c1-90 <<<"$text")"; fi
done < <(grep -rnE "$PAT" --include='*.R' --include='*.Rmd' --include='*.sh' --include='*.py' \
           --include='*.md' --include='*.tsv' --exclude-dir=results . 2>/dev/null | sed 's|^\./||')

# ---- D. stray files -----------------------------------------------------------
while read -r f; do warn "D stray file: ${f#./}"; done < <(find . -path ./results -prune -o \
  \( -name Rplots.pdf -o -name .Rhistory -o -name '*~' -o -name '*.swp' -o -name .DS_Store -o -name __pycache__ \) -print)

# ---- E. large files outside results/ -----------------------------------------
# git-ignored data (shipped via Zenodo, 1_input_data/computed*) are intended -> not reported
while read -r f; do git check-ignore -q "$f" 2>/dev/null && continue
  warn "E large file (>50 MB) outside results/, not git-ignored: ${f#./}"; done < <(find . -path ./results -prune -o -type f -size +50M -print)

# ---- F. orphan candidates -----------------------------------------------------
mentions=$(cat $runners $(ls */*.Rmd */*/*.Rmd 2>/dev/null) PAPER_MAP.tsv 2>/dev/null)
for d in $STEPDIRS; do
  [ -d "$d" ] || continue
  while read -r f; do
    b=$(basename "$f")
    case "$b" in run*.sh) continue;; esac
    grep -qF "$b" <<<"$mentions" || info "F not called by a runner/notebook/PAPER_MAP: $f"
  done < <(find "$d" -type f \( -name '*.R' -o -name '*.py' -o -name '*.sh' \) | sort)
done

echo "---- summary: ${nok} references OK, ${nerr} ERROR, ${nwarn} WARN, ${ninfo} INFO ($REL)"
[ "$nerr" -eq 0 ]
