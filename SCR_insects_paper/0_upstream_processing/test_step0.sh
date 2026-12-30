#!/usr/bin/env bash
# Small test of three topics of step 0: alignments, conservation, RNA structures. About one minute, no download.
# Four real genes of chromosome 4 (test_data/) go through the scripts; the results are compared with the published values.
# Usage: conda activate scr_step0; bash test_step0.sh [output folder, default ./step0_test]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); T=$HERE/test_data; OUT=${1:-$PWD/step0_test}
[ ! -e "$OUT" ] || { echo "STOP: $OUT exists already. Delete it or give another folder." >&2; exit 1; }
for t in rnazWindow.pl RNAz; do command -v $t >/dev/null || { echo "STOP: $t not found. Type: conda activate scr_step0" >&2; exit 1; }; done
python3 -c "import pyaln, Bio, pandas" || { echo "STOP: Python modules missing. Type: conda activate scr_step0" >&2; exit 1; }
mkdir -p "$OUT"

echo "1. cut the alignments"
python3 "$HERE/alignments/get_alignments.py" --regions "$T/regions.tsv" --chain "$T/dm3ToDm6_chr4.over.chain.gz" \
  --maf "$T/chr4.maf.gz" --out "$OUT/alignments" --write-maf
echo "2. conservation, and 3. RNA structures (at the same time)"
python3 "$HERE/conservation/conservation_from_alignments.py" --main-dir "$OUT/alignments/main" \
  --second-dir "$OUT/alignments/extension" --out-dir "$OUT/conservation" --summary-gaps n > "$OUT/conservation.log" 2>&1 & C=$!
bash "$HERE/rna_structures/rnaz_screen.sh" --maf-dir "$OUT/alignments/mrna_maf" --out "$OUT/rnaz" --jobs 4 > "$OUT/rnaz.log" 2>&1 & R=$!
wait $C || { echo "FAILED: see $OUT/conservation.log" >&2; exit 1; }
wait $R || { echo "FAILED: see $OUT/rnaz.log" >&2; exit 1; }
python3 "$HERE/rna_structures/rnaz_summary.py" --mode windows --rnaz-dir "$OUT/rnaz/rnaz" \
  --transcript-gtf "$OUT/alignments/mrna_dm6.gtf" --out-prefix "$OUT/windows" >> "$OUT/rnaz.log"

python3 - "$T" "$OUT" <<'PY'
import re
import sys
import pandas as pd
T, OUT = sys.argv[1:]
good = True
rep = pd.read_csv(f"{OUT}/alignments/report.tsv", sep="\t")
ok = (rep.status == "ok").all() and len(rep) == 12
good &= ok
print("OK  " if ok else "DIFF", f"alignments: {(rep.status == 'ok').sum()} of 12 complete")
for r in ("main", "second"):
    a = pd.read_csv(f"{OUT}/conservation/info_about_positions_{r}.tsv", sep="\t").set_index("gene_ID").sort_index()
    b = pd.read_csv(f"{T}/published_conservation_{r}.tsv", sep="\t").set_index("gene_ID").sort_index()
    n = [c for c in b.columns if c != "orf_type"]
    ok = list(a.index) == list(b.index)
    if ok:
        x, y = a[n].astype(float), b[n].astype(float)
        same = ((x - y).abs() < 1e-6) | (x.isna() & y.isna())
        ok = bool(same.values.all())
        print("OK  " if ok else "DIFF", f"conservation, {r}: {int(same.values.sum())} of {same.size} values equal the published ones")
    else:
        print("DIFF", f"conservation, {r}: the genes differ")
    good &= ok
def windows(path):
    d = {}
    for l in open(path):
        f = l.split("\t")
        k = (f[0], f[3], f[4])
        d[k] = max(d.get(k, 0), float(re.search(r"RNAz_p_score ([\d.]+)", l)[1]))
    return d
a, b = windows(f"{OUT}/windows.gtf"), windows(f"{T}/published_rnaz_windows.gtf")
n = sum(k in a and abs(a[k] - b[k]) < 0.05 for k in b)
ok = n >= 0.8 * len(b)      # RNAz draws species at random, so a few windows may differ
good &= ok
print("OK  " if ok else "DIFF", f"RNA structures: {n} of {len(b)} published windows found again ({len(a) - n} other windows)")
print("ALL OK" if good else "NOT OK")
sys.exit(not good)
PY
