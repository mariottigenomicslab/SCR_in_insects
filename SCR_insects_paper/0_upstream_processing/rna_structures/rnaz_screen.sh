#!/usr/bin/env bash
# =============================================================================
# C15 step 1/2 - RNAz screen for conserved RNA structures (bioRxiv v1, faithful)
#
# What it does
#   For every per-gene multiple alignment (one MAF file per gene, Drosophila
#   species only), it slides 120-nt windows along the alignment, keeps windows
#   that pass alignment-quality filters, subsamples sequences, and asks RNAz
#   whether each window looks like a conserved, thermodynamically stable RNA
#   structure. It then clusters overlapping positive windows into loci.
#
# NOT deterministic: rnazSelectSeqs.pl draws random sequence subsets and takes
#   no seed, so repeated runs differ slightly. See README.md.
#
# Reads   : --maf-dir (one alignment per gene), --transcript-gtf (route maf_local only)
# Writes  : <out>/rnaz/<gene>.rnaz   raw RNAz output, one record per window
#           <out>/gff/<gene>.gff     clustered loci + windows, P > --p-filter
#           <out>/commands.txt       the exact command line run for each gene
#           <out>/run_info.txt       tool versions and parameters
# Needs   : the RNAz 2.x suite on PATH, or --rnaz-bin <folder>; ~1 CPU per job, little RAM
# =============================================================================
set -euo pipefail

MAF_DIR=""; OUT=""; ROUTE="maf_fasta_maf"; JOBS=4; P_FILTER="0.5"
TRANSCRIPT_GTF=""; RNAZ_BIN=""; LIMIT=0

usage() { sed -n '2,40p' "$0"; exit 1; }
while [ $# -gt 0 ]; do
  case "$1" in
    --maf-dir)        MAF_DIR=$2; shift 2;;
    --out)            OUT=$2; shift 2;;
    --route)          ROUTE=$2; shift 2;;          # maf_fasta_maf | maf_local
    --jobs)           JOBS=$2; shift 2;;
    --p-filter)       P_FILTER=$2; shift 2;;       # rnazFilter.pl threshold (original: 0.5)
    --transcript-gtf) TRANSCRIPT_GTF=$2; shift 2;; # needed by route maf_local (strand)
    --rnaz-bin)       RNAZ_BIN=$2; shift 2;;
    --limit)          LIMIT=$2; shift 2;;          # first N genes only (testing)
    -h|--help)        usage;;
    *) echo "unknown argument: $1" >&2; usage;;
  esac
done
[ -n "$MAF_DIR" ] && [ -n "$OUT" ] || usage
[ -d "$MAF_DIR" ] || { echo "no such alignment directory: $MAF_DIR" >&2; exit 1; }

case "$ROUTE" in
  maf_fasta_maf) NUM_SEQS=7;  NUM_SAMPLES=3;;      # rep1, the published route
  maf_local)     NUM_SEQS=10; NUM_SAMPLES=2;;      # rep2/rep3, alternative route
  *) echo "unknown route: $ROUTE (maf_fasta_maf | maf_local)" >&2; exit 1;;
esac
if [ "$ROUTE" = maf_local ] && [ -z "$TRANSCRIPT_GTF" ]; then
  echo "route maf_local needs --transcript-gtf (strand decides RNAz -f vs -r)" >&2; exit 1
fi

export PATH="$RNAZ_BIN:$PATH"
for t in rnazWindow.pl rnazSelectSeqs.pl RNAz rnazCluster.pl rnazFilter.pl rnazIndex.pl; do
  command -v "$t" >/dev/null || { echo "missing tool: $t" >&2; exit 1; }
done

mkdir -p "$OUT/rnaz" "$OUT/gff"
{ echo "route=$ROUTE  window=120  slide=20  min-length=120  max-gap=0.7  max-masked=0.1"
  echo "min-seqs=2  min-id=50  max-seqs=23  num-seqs=$NUM_SEQS  num-samples=$NUM_SAMPLES"
  echo "RNAz --cutoff=0.5   rnazFilter.pl P>$P_FILTER   jobs=$JOBS"
  echo "maf_dir=$MAF_DIR"
  echo "RNAz: $(RNAz -V 2>&1 | head -1)   (published analyses used RNAz 2.1.1)"
  echo "rnazWindow.pl: $(command -v rnazWindow.pl)"
  echo "date: $(date -Is)"
} > "$OUT/run_info.txt"

# gene id from the alignment file name: FBgn0000008.* , maf_parse.FBgn0000008.maf ,
# FBgn0000008_maf_bclocks_local_ccordinates.maf are all accepted.
gene_of() { basename "$1" | grep -oE 'FBgn[0-9]+' | head -1; }

: > "$OUT/commands.txt"
n=0
for f in "$MAF_DIR"/*; do
  [ -f "$f" ] || continue
  gene=$(gene_of "$f"); [ -n "$gene" ] || { echo "skip (no FBgn in name): $f" >&2; continue; }
  # route maf_local was run on the local-coordinate files only
  if [ "$ROUTE" = maf_local ] && ! basename "$f" | grep -q 'maf_bclocks_local_ccordinates.maf'; then continue; fi
  if [ "$ROUTE" = maf_fasta_maf ]; then
    STRAND_FLAG="-f"            # the original script has no strand branch: always forward
  else
    strand=$(grep -m1 "$gene" "$TRANSCRIPT_GTF" | awk 'NR==1{print $7}')
    if [ "$strand" = "+" ]; then STRAND_FLAG="-f"; else STRAND_FLAG="-r"; fi
  fi
  printf '%s\n' "rnazWindow.pl --window=120 --slide=20 -m 120 '$f' --max-gap=0.7 --max-masked=0.1 --min-seqs=2 --min-id=50 --max-seqs=23 | rnazSelectSeqs.pl --num-seqs=$NUM_SEQS --num-samples=$NUM_SAMPLES | RNAz $STRAND_FLAG --cutoff=0.5 > '$OUT/rnaz/$gene.rnaz' && rnazCluster.pl -w -l '$OUT/rnaz/$gene.rnaz' | rnazFilter.pl 'P>$P_FILTER' | rnazIndex.pl --gff -w -l > '$OUT/gff/$gene.gff'" >> "$OUT/commands.txt"
  n=$((n+1)); [ "$LIMIT" -gt 0 ] && [ "$n" -ge "$LIMIT" ] && break
done
echo "genes to screen: $n"
[ "$n" -gt 0 ] || { echo "nothing to do" >&2; exit 1; }

# An empty alignment or a gene with no passing window makes one pipe fail; that is
# expected for some genes, so a single failure must not stop the whole screen.
xargs -a "$OUT/commands.txt" -d '\n' -P "$JOBS" -I CMD bash -c 'CMD' || true
echo "done: $(ls "$OUT/rnaz" | wc -l) rnaz files, $(ls "$OUT/gff" | wc -l) gff files in $OUT"
