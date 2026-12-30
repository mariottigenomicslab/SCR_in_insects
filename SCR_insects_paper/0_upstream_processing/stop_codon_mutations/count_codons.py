#!/usr/bin/env python3
"""Count which codon each read carries at every annotated stop codon.

    count_codons.py stop_codons.bed reads.bam RUN output.tsv.gz

A read is counted if it maps to one place only (mapping quality 60), covers all three bases, and has base quality
>= 20 at each. Codons are written as on the transcript. Stop codons split by an intron are included.
"""
import collections
import gzip
import sys

import pysam

MINQ = 20
MINMAPQ = 60
COMP = str.maketrans("ACGTN", "TGCAN")


def codon_positions(stops_path):
    """transcript -> (chrom, strand, gene, 3 genomic 0-based positions in transcript order)."""
    pieces = collections.defaultdict(list)
    meta = {}
    for line in open(stops_path):
        chrom, s, e, gene, tx, strand = line.rstrip("\n").split("\t")
        pieces[tx].extend(range(int(s), int(e)))
        meta[tx] = (chrom, strand, gene)
    out = {}
    for tx, pos in pieces.items():
        chrom, strand, gene = meta[tx]
        pos = sorted(set(pos))
        if len(pos) != 3:
            continue
        if strand == "-":
            pos = pos[::-1]
        out[tx] = (chrom, strand, gene, tuple(pos))
    return out


def main():
    stops_path, bam_path, run, out_path = sys.argv[1:5]
    txs = codon_positions(stops_path)
    unique = collections.defaultdict(list)          # (chrom, strand, positions) -> transcripts
    for tx, (chrom, strand, gene, pos) in txs.items():
        unique[(chrom, strand, pos)].append((gene, tx))
    bam = pysam.AlignmentFile(bam_path)
    with gzip.open(out_path, "wt") as out:
        out.write("run\tchrom\tstrand\tpos1_based\tgenes\ttranscripts\tdepth\tcodon_counts\n")
        for (chrom, strand, pos), members in sorted(unique.items()):
            counts = collections.Counter()
            lo, hi = min(pos), max(pos) + 1
            for read in bam.fetch(chrom, lo, hi):
                if (read.is_secondary or read.is_supplementary or read.is_duplicate
                        or read.is_unmapped or read.mapping_quality < MINMAPQ):
                    continue
                if read.reference_start > lo or read.reference_end < hi:
                    continue
                qmap = {r: q for q, r in read.get_aligned_pairs(matches_only=True)
                        if lo <= r < hi}
                if not all(p in qmap for p in pos):
                    continue
                seq, qual = read.query_sequence, read.query_qualities
                if any(qual[qmap[p]] < MINQ for p in pos):
                    continue
                codon = "".join(seq[qmap[p]] for p in pos)
                if strand == "-":
                    codon = codon.translate(COMP)
                counts[codon] += 1
            depth = sum(counts.values())
            genes = ",".join(sorted({g for g, _ in members}))
            trs = ",".join(sorted(t for _, t in members))
            cc = ",".join(f"{c}:{n}" for c, n in counts.most_common())
            out.write(f"{run}\t{chrom}\t{strand}\t{','.join(str(p + 1) for p in pos)}\t"
                      f"{genes}\t{trs}\t{depth}\t{cc}\n")


if __name__ == "__main__":
    main()
