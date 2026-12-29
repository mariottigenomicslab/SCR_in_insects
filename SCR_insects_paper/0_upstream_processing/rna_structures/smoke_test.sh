#!/usr/bin/env bash
# =============================================================================
# C15 plumbing test - no project data, no protected paths.
#
# Purpose: check that rnaz_screen.sh and rnaz_summary.py run end to end
#   with the installed RNAz suite, and that both summary modes emit exactly the
#   9-column layout of the published reference GTFs. It proves the plumbing, NOT
#   the biology: the alignment is synthetic (a hairpin planted in random
#   sequence, with compensatory substitutions across species).
#
# Writes only into ./rnaz_smoke_test (deleted and recreated
#   each run), or $C15_SMOKE_DIR if set. Never writes outside the working directory.
# Runtime a few seconds.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${C15_SMOKE_DIR:-$PWD/rnaz_smoke_test}
rm -rf "$WORK"; mkdir -p "$WORK/maf"

/usr/bin/python3 -I - "$WORK" <<'PY'
import random, sys
random.seed(11)
work = sys.argv[1]
species = ["dm6", "droSim1", "droSec1", "droYak3", "droEre2", "droAna3", "dp4", "droWil2"]
stem = "".join(random.choice("ACGU".replace("U", "T")) for _ in range(30))
comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
hairpin = stem + "GAAA" + "".join(comp[b] for b in reversed(stem))      # 64 nt hairpin
flank = lambda n: "".join(random.choice("ACGT") for _ in range(n))
base = flank(80) + hairpin + flank(96)                                  # 240 nt

def mutate(seq, rate):
    s = list(seq)
    # unpaired/flanking positions drift freely
    for i in list(range(0, 80)) + list(range(80 + 30, 80 + 34)) + list(range(80 + 64, len(s))):
        if random.random() < rate:
            s[i] = random.choice("ACGT")
    # stem positions change in compensating pairs, keeping the structure intact
    for k in range(30):
        if random.random() < rate:
            nb = random.choice("ACGT")
            s[80 + k] = nb
            s[80 + 63 - k] = comp[nb]
    return "".join(s)

for gene in ("FBgn0000001", "FBgn0000002"):
    with open("%s/maf/%s.maf" % (work, gene), "w") as fh:
        fh.write("##maf version=1\n\na score=0.0\n")
        for sp in species:
            seq = base if sp == "dm6" else mutate(base, 0.12)
            fh.write("s %-10s %6d %4d + %8d %s\n" % (sp, 0, len(seq), len(seq), seq))
        fh.write("\n")

# a minimal transcript GTF, same shape as Dm6_all_genes_transcript_liftover.gtf
with open("%s/transcripts.gtf" % work, "w") as fh:
    fh.write('chr2L\tFlyBase\ttranscript\t1\t240\t.\t+\t.\tgene_id "FBgn0000001"; transcript_id "FBtr0000001";\n')
    fh.write('chr3R\tFlyBase\ttranscript\t1\t240\t.\t-\t.\tgene_id "FBgn0000002"; transcript_id "FBtr0000002";\n')
PY

bash "$HERE/rnaz_screen.sh" --maf-dir "$WORK/maf" --out "$WORK/run" --jobs 2

echo "--- raw rnazIndex GFF (field layout the parser relies on) ---"
head -3 "$WORK"/run/gff/*.gff || true

for mode in loci windows; do
  echo "--- summary mode $mode ---"
  dir_opt=(--gff-dir "$WORK/run/gff"); [ "$mode" = windows ] && dir_opt=(--rnaz-dir "$WORK/run/rnaz")
  /usr/bin/python3 -I "$HERE/rnaz_summary.py" --mode "$mode" "${dir_opt[@]}" \
    --transcript-gtf "$WORK/transcripts.gtf" --out-prefix "$WORK/summary_$mode"
  head -2 "$WORK/summary_$mode.gtf"
done
CONDA_PY=${CONDA_PY:-python3}
if "$CONDA_PY" -c "import pyaln" 2>/dev/null; then
  awk '$1=="s"{printf ">%s\n%s\n", $2, $7}' "$WORK/maf/FBgn0000001.maf" > "$WORK/FBgn0000001.fasta"
  "$CONDA_PY" "$HERE/rnaalifold_window.py" --alignment "$WORK/FBgn0000001.fasta" \
      --start 84 --end 147 --out-dir "$WORK/alifold" | tail -3
  # the planted hairpin is a 30-bp stem closed by a GAAA loop: expect a long helix
  if grep -qE '^[(]{10,}' "$WORK/alifold/window_84_147_ali.alifold"; then
    echo "OK   RNAalifold recovered the planted hairpin"
  else
    echo "DIFF RNAalifold did not recover the planted hairpin"
  fi
else
  echo "skipped: no pyaln in $CONDA_PY"
fi

echo "work dir: $WORK"
