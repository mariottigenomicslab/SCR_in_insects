#!/usr/bin/env python3
"""Cut one alignment per gene out of the UCSC whole-genome alignment (multiz27way, dm6).

Reads
  --regions  table (tab, may be .gz) with the columns
             region  gene_id  chrom  strand  exons  transcript_id      exons = start-end,start-end (1-based, FlyBase r5.57 = dm3)
  --chain    dm3ToDm6.over.chain.gz (UCSC): converts the FlyBase r5.57 positions to dm6
  --maf      one or more files chr*.maf.gz (UCSC multiz27way)
Writes
  <out>/<region>/<gene_id>.fasta   aligned sequences, 5' to 3' of the gene, one line of text per species
  <out>/<region>_maf/<gene_id>.maf the same as one MAF block (only with --write-maf; used by the RNAz screen)
  <out>/<region>_dm6.gtf           the positions in dm6 (only with --write-maf)
  <out>/report.tsv                 one line per gene and region: ok, or why there is no file

Only the 23 Drosophila species are kept. A species appears when at least one of its bases is aligned to the
region; its missing parts are gaps. Standard library only. The files are read once, from start to end.
"""
import argparse
import bisect
import gzip
import os
import sys
from collections import defaultdict

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def is_drosophila(db):
    return db == "dm6" or db.startswith("dro") or db.startswith("dp")


def read_chain(path, chroms):
    """{old chromosome: [(score, new chromosome, new strand, new size, block starts, blocks)]}, best chain first."""
    chains, cur = defaultdict(list), None
    with opener(path) as fh:
        for line in fh:
            f = line.split()
            if not f:
                cur = None
            elif f[0] == "chain":
                cur = None
                if f[2] in chroms:
                    t, q = int(f[5]), int(f[10])
                    cur = (int(f[1]), f[7], f[9], int(f[8]), [], [])
                    chains[f[2]].append(cur)
            elif cur is not None:
                size = int(f[0])
                cur[4].append(t)
                cur[5].append((t, t + size, q))
                if len(f) == 3:
                    t += size + int(f[1])
                    q += size + int(f[2])
    for c in chains.values():
        c.sort(key=lambda x: -x[0])
    return chains


def lift(chains, chrom, start, end):
    """0-based half-open interval dm3 -> dm6; None if its two ends are not in the same chain."""
    for _, new, strand, size, starts, blocks in chains.get(chrom, []):
        pos = []
        for p in (start, end - 1):
            i = bisect.bisect_right(starts, p) - 1
            if i < 0 or p >= blocks[i][1]:
                break
            pos.append(blocks[i][2] + p - blocks[i][0])
        if len(pos) == 2:
            if strand == "-":
                return new, size - 1 - pos[1], size - pos[0], "-"
            return new, pos[0], pos[1] + 1, "+"
    return None


def read_regions(path):
    with opener(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            r["exons"] = sorted(tuple(map(int, e.split("-"))) for e in r["exons"].split(","))
            yield r


def blocks_of(path):
    """Yield the blocks of a MAF file as {assembly: (start, size, sequence)}."""
    rows = {}
    with opener(path) as fh:
        for line in fh:
            if line[0] == "s":
                _, src, start, size, _, _, seq = line.split()
                db = src.split(".", 1)[0]
                if is_drosophila(db) and db not in rows:
                    rows[db] = (src, int(start), int(size), seq)
            elif line[0] == "a" and rows:
                yield rows
                rows = {}
    if rows:
        yield rows


def columns(seq, first, last):
    """Alignment columns that hold the bases first..last-1 (counted without gaps) of the reference row."""
    n, a = 0, None
    for i, c in enumerate(seq):
        if c != "-":
            if n == first:
                a = i
            n += 1
            if n == last:
                return a, i + 1
    raise ValueError("block shorter than expected")


def join(pieces, strand):
    """Pieces in genome order -> {species: sequence}, in the direction of the gene."""
    species = []
    for _, rows in pieces:
        species += [s for s in rows if s not in species]
    species.sort(key=lambda s: s != "dm6")
    out = {}
    for sp in species:
        s = "".join(rows.get(sp, "-" * len(rows["dm6"])) for _, rows in pieces)
        if s.strip("-"):                    # a species with gaps only is left out, as in the paper
            out[sp] = s.translate(COMP)[::-1] if strand == "-" else s
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--chain", required=True)
    ap.add_argument("--maf", required=True, nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--write-maf", action="store_true")
    a = ap.parse_args()

    regions = list(read_regions(a.regions))
    chains = read_chain(a.chain, {"chr" + r["chrom"].replace("chr", "") for r in regions})
    todo, status = defaultdict(list), {}
    for k, r in enumerate(regions):
        new = [lift(chains, "chr" + r["chrom"].replace("chr", ""), s - 1, e) for s, e in r["exons"]]
        if None in new or len({(n[0], n[3]) for n in new}) != 1:
            status[k] = "position not found in dm6"
            continue
        r["dm6"] = new
        r["strand6"] = r["strand"] if new[0][3] == "+" else {"+": "-", "-": "+"}[r["strand"]]
        r["pieces"] = []
        r["length"] = sum(n[2] - n[1] for n in new)
        for n in new:
            todo[n[0]].append((n[1], n[2], k))

    for path in a.maf:
        chrom = os.path.basename(path).split(".maf")[0]
        wanted = sorted(todo.pop(chrom, []))
        if not wanted:
            print(f"{chrom}: no region here", file=sys.stderr)
            continue
        active, nxt = [], 0
        for rows in blocks_of(path):
            _, b, size, ref = rows["dm6"]
            e = b + size
            while nxt < len(wanted) and wanted[nxt][0] < e:
                active.append(wanted[nxt])
                nxt += 1
            active = [w for w in active if w[1] > b]
            for s, t, k in active:
                lo, hi = max(s, b), min(t, e)
                if lo < hi:
                    i, j = columns(ref, lo - b, hi - b)
                    if s < b:                       # the region runs on into the neighbouring block:
                        i = 0                       # keep the columns at the edge where dm6 has a gap
                    if t > e:
                        j = len(ref)
                    regions[k]["pieces"].append((lo, {sp: v[3][i:j] for sp, v in rows.items()}))
            if nxt == len(wanted) and not active:
                break
        print(f"{chrom}: {len({w[2] for w in wanted})} regions", file=sys.stderr)

    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "report.tsv"), "w") as rep:
        rep.write("region\tgene_id\tstatus\tlength\tn_species\n")
        for k, r in enumerate(regions):
            nsp = 0
            if k not in status and any(n[0] in todo for n in r["dm6"]):
                status[k] = "chromosome file not given"
            if k not in status:
                r["pieces"].sort(key=lambda p: p[0])
                got = sum(len(p[1]["dm6"].replace("-", "")) for p in r["pieces"])
                if got == 0:
                    status[k] = "not in the alignment"
                else:
                    status[k] = "ok" if got == r["length"] else f"incomplete: {got} of {r['length']} nt"
                    aln = join(r["pieces"], r["strand6"])
                    nsp = len(aln)
                    d = os.path.join(a.out, r["region"])
                    os.makedirs(d, exist_ok=True)
                    with open(os.path.join(d, r["gene_id"] + ".fasta"), "w") as fh:
                        for sp, s in aln.items():
                            fh.write(f">{sp}\n{s}\n")
                    if a.write_maf:
                        os.makedirs(d + "_maf", exist_ok=True)
                        with open(os.path.join(d + "_maf", r["gene_id"] + ".maf"), "w") as fh:
                            fh.write("##maf version=1 scoring=none\n\na score=0.00\n")
                            for sp, s in aln.items():
                                n = len(s.replace("-", ""))
                                fh.write(f"s {sp:<10} 0 {n:>6} + {n:>6} {s}\n")
                            fh.write("\n")
            rep.write(f"{r['region']}\t{r['gene_id']}\t{status[k]}\t{r.get('length', 'NA')}\t{nsp}\n")
    if a.write_maf:
        for region in dict.fromkeys(r["region"] for r in regions):
            with open(os.path.join(a.out, region + "_dm6.gtf"), "w") as fh:
                for r in regions:
                    if r["region"] == region:
                        for c, s, e, _ in r.get("dm6", []):
                            fh.write(f"{c}\tFlyBase\ttranscript\t{s + 1}\t{e}\t.\t{r['strand6']}\t.\t"
                                     f"gene_id {r['gene_id']}; transcript_id {r.get('transcript_id', 'NA')};\n")
    ok = sum(v == "ok" for v in status.values())
    print(f"{ok} of {len(regions)} alignments complete; see {a.out}/report.tsv")


if __name__ == "__main__":
    main()
