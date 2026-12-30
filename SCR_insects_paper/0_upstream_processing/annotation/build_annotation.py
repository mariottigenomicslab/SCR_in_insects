#!/usr/bin/env python3
"""C02 - rebuild the three-region annotation (as published).

Re-implements the original chain
(steps A1-A4, B5-B11, D15-D19) in one standard-library script.

Two original steps depended on M. Mariotti's MMlib (no longer importable here),
so they are re-implemented and validated against the published GTFs:
  * extend_orfs.py -only_down : from codon 1-3 of each 3'UTR, walk codon by codon
    to the first in-frame stop (TAG/TAA/TGA), stop included.
  * restore_genomic_coordinates.py : map 3'UTR-relative positions onto the
    3'UTR exons of the same transcript (strand-aware, spliced).
Everything else follows the authors' original scripts.

Not reproduced here (inputs not yet available): one-transcript-per-gene selection
(Rmd in ~/R), manual selenoprotein edits, removal of the 1,180 transcripts
(D2), true-negative GTFs (D5). The comparison therefore uses the transcript
set of each reference GTF.

Usage:
  python3 -I c02_build_annotation.py --gff dmel-all-r5.57.gff.gz \
      --utr-fasta dmel-all-three_prime_UTR-r5.57.fasta.gz \
      --ref-dir <folder with the published annotation files> --out my_annotation
"""
import argparse
import gzip
import os
import re
from collections import defaultdict

STOPS = {"TAG", "TAA", "TGA"}


# ---------------------------------------------------------------- input parsing
def read_gff(path):
    """CDS and three_prime_UTR exons per transcript, transcript->gene, transcript->chrom/strand."""
    cds, utr3 = defaultdict(list), defaultdict(list)
    tx_gene, tx_loc = {}, {}
    exon_len, utr5_len = defaultdict(int), defaultdict(int)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            chrom, feat, start, end, strand, attr = f[0], f[2], int(f[3]), int(f[4]), f[6], f[8]
            a = dict(kv.split("=", 1) for kv in attr.split(";") if "=" in kv)
            if feat == "mRNA":
                tx_gene[a["ID"]] = a.get("Parent", "")
            elif feat in ("exon", "five_prime_UTR"):
                for tx in a.get("Parent", "").split(","):
                    (exon_len if feat == "exon" else utr5_len)[tx] += end - start + 1
            elif feat in ("CDS", "three_prime_UTR"):
                for tx in a.get("Parent", "").split(","):
                    (cds if feat == "CDS" else utr3)[tx].append((start, end))
                    tx_loc[tx] = (chrom, strand)
    read_gff.lengths = (exon_len, utr5_len)   # for write_derived (mrna_length, 5utr_length)
    return cds, utr3, tx_gene, tx_loc


def read_fasta(path):
    seqs, lens, name, buf = {}, {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
                m = re.search(r"length=(\d+);", line)
                lens[name] = int(m.group(1))
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs, lens


# ---------------------------------------------------------------- interval helpers
def ordered(exons, strand):
    """Exons sorted 5'->3' along the transcript."""
    return sorted(set(exons), reverse=(strand == "-"))


def local_to_genome(exons, strand, lstart, lend):
    """Map 1-based inclusive transcript-relative [lstart, lend] onto genomic exon pieces."""
    out, offset = [], 0
    for s, e in ordered(exons, strand):
        n = e - s + 1
        a, b = max(lstart, offset + 1), min(lend, offset + n)
        if a <= b:
            if strand == "+":
                out.append((s + (a - offset - 1), s + (b - offset - 1)))
            else:
                out.append((e - (b - offset - 1), e - (a - offset - 1)))
        offset += n
    if sum(e - s + 1 for s, e in out) != lend - lstart + 1:
        return None  # runs past the end of the region
    return sorted(out)


def spliced_trim(exons, strand, start_trim, end_trim):
    """pyranges spliced_subsequence(start=start_trim, end=-end_trim) equivalent."""
    total = sum(e - s + 1 for s, e in set(exons))
    if total - start_trim - end_trim <= 0:
        return None
    return local_to_genome(exons, strand, start_trim + 1, total - end_trim)


def extend_downstream(seq, first=1):
    """End (1-based, stop included) of the ORF that starts at UTR position `first`.

    Returns (end, found_stop). With first=1 the end equals the ORF length L.
    Without an in-frame stop, the ORF is assumed to run to the last complete codon
    of the UTR (MMlib behaviour UNVERIFIED; flagged)."""
    i = first - 1
    while i + 3 <= len(seq):
        if seq[i:i + 3] in STOPS:
            return i + 3, True
        i += 3
    return i, False


# ---------------------------------------------------------------- build
def build(args):
    cds, utr3, tx_gene, tx_loc = read_gff(args.gff)
    seqs, ulen = read_fasta(args.utr_fasta)
    regions = {k: {} for k in ("main_orf", "second_orf", "downstream_disk",
                               "downstream_workbook", "downstream_114nt",
                               "tn_second_orf", "tn_downstream")}
    log = defaultdict(int)

    # A. main ORF: CDS trimmed 18 nt (5') and 15 nt (3')
    for tx, ex in cds.items():
        r = spliced_trim(ex, tx_loc[tx][1], 18, 15)
        if r:
            regions["main_orf"][tx] = r

    # B/D. second ORF and downstream regions, from 3'UTR sequences
    for tx, seq in seqs.items():
        if tx not in utr3 or len(seq) < 3:      # parse_fasta_file_three_prime.py skips < 3 nt
            log["utr_missing_or_lt3"] += 1
            continue
        strand, U = tx_loc[tx][1], ulen[tx]
        L, found = extend_downstream(seq)
        if not found:
            log["no_inframe_stop"] += 1
        ex = utr3[tx]
        # second ORF: local 1..L, then spliced_subsequence(start=6)
        if L > 6:
            r = local_to_genome(ex, strand, 7, L)
            if r:
                regions["second_orf"][tx] = r
        # D15 region: stop+1 .. stop+n, kept if L > 6
        # D16 filter (select_transcript_with_appropiate_UTR.py): U > 15 and L + n <= U
        #   on-disk scripts (used for the published GTF): n = min(L, 114)
        #   Workbook text (earlier version, kept for comparison): n = min(L+1, 115)
        for key, n in (("downstream_disk", min(L, 114)),
                       ("downstream_workbook", min(L + 1, 115))):
            if L > 6 and U > 15 and L + n <= U:
                r = local_to_genome(ex, strand, L + 1, L + n)
                if r:
                    regions[key][tx] = r
        # D19 114-nt variant (select_region_downstream_second_orf.py)
        if U > 30:
            if L + 30 < U < L + 114:
                n = U - L
            elif L + 30 < U and L + 114 < U:
                n = 114
            else:
                n = 0                               # includes the L+114 == U quirk
            if n:
                r = local_to_genome(ex, strand, L + 1, L + n)
                if r:
                    regions["downstream_114nt"][tx] = r
        # T. true negatives (~/scripts/true_negatives_set_pipeline):
        #   candidates: L == 3 and that codon is a stop ("double stop"), or L == 6;
        #   their ORF starts right after the second stop (codon 4-6 or 7-9:
        #   change_offset_coord_for_extension.py) and runs to the next in-frame stop
        #   (extend_orfs.py), kept if its end <= UTR length.
        if (L == 3 and seq[:3] in STOPS) or L == 6:
            s = L + 1
            e, found_tn = extend_downstream(seq, s)
            if e >= s + 2 and e <= U:
                log["tn_candidates_kept"] += 1
                r = local_to_genome(ex, strand, s + 6, e)        # spliced_subsequence(start=6)
                if r:
                    regions["tn_second_orf"][tx] = r
                # 114_or_second_orf_downstream_stop_codon_true_negatives.py: region e+1 .. e+min(M,114), M = e-s+1 > 6
                # select_transcript_with_appropiate_UTR_true_negatives.py: U > 15 and e + min(e,114) <= U
                # (faithful quirk: the filter uses the END coordinate e, not the ORF length M)
                M = e - s + 1
                if M > 6 and U > 15 and e + min(e, 114) <= U:
                    r = local_to_genome(ex, strand, e + 1, e + min(M, 114))
                    if r:
                        regions["tn_downstream"][tx] = r
    return regions, tx_gene, tx_loc, log, cds


# ---------------------------------------------------------------- output / compare
def write_gtf(path, reg, tx_gene, tx_loc, suffix=""):
    with open(path, "w") as fh:
        for tx in sorted(reg):
            chrom, strand = tx_loc[tx]
            for s, e in reg[tx]:
                fh.write(f'{chrom}\tc02_rebuild\tCDS\t{s}\t{e}\t.\t{strand}\t.\t'
                         f'gene_id "{tx_gene.get(tx, "NA")}"; transcript_id "{tx}{suffix}";\n')


def read_ref(path):
    """Read a published annotation file. The two files used only by featureCounts are not in the downloaded data:
    they are in ../riboseq_reads/featurecounts_annotation/ (compressed)."""
    if not os.path.exists(path):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "riboseq_reads",
                            "featurecounts_annotation", os.path.basename(path) + ".gz")
    ref = defaultdict(list)
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r'transcript_id "?([^";]+)', f[8])
            tx = m.group(1)
            kind = "second" if tx.endswith("_second_orf") else "main"
            tx = tx.replace("_main_orf", "").replace("_second_orf", "")
            ref[(kind, tx)].append((int(f[3]), int(f[4])))
    return {k: sorted(v) for k, v in ref.items()}


def compare(name, ref, kind, rebuilt):
    keys = [tx for (k, tx) in ref if k == kind]
    same = [tx for tx in keys if rebuilt.get(tx) == ref[(kind, tx)]]
    missing = [tx for tx in keys if tx not in rebuilt]
    diff = [tx for tx in keys if tx in rebuilt and rebuilt[tx] != ref[(kind, tx)]]
    return dict(reference=name, kind=kind, n_ref=len(keys), identical=len(same),
                differ=len(diff), absent_in_rebuild=len(missing),
                examples_differ=",".join(diff[:5]), examples_absent=",".join(missing[:5]))


FINAL = [  # (published file name, [(rebuilt region, transcript-id suffix)], selenoprotein patch)
    ("main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf",
     [("main_orf", "_main_orf")], "main_orf.gtf"),
    ("main_second_orf_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf",
     [("main_orf", "_main_orf"), ("second_orf", "_second_orf")], "main_second_orf_featurecounts.gtf"),
    ("second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf",
     [("second_orf", "_second_orf")], "second_orf.gtf"),
    ("region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf",
     [("downstream_disk", "")], "downstream_region.gtf"),
    ("114nt_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_selenoproteins.gtf",
     [("downstream_114nt", "")], "downstream_114nt.gtf"),
    ("true_negatives_second_orf_6_5utr_0_3utr_one_transcript_per_gene.gtf",
     [("tn_second_orf", "_second_orf")], None),
    ("region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_true_negatives.gtf",
     [("tn_downstream", "")], None),
]


def final_files(args, regions, tx_gene, tx_loc):
    """Published-equivalent GTFs: selected transcripts (select_one_transcript_appris.py)
    plus the manual selenoprotein lines; then a two-way interval comparison."""
    sel = set()
    with open(args.selection) as fh:
        next(fh)
        for line in fh:
            sel.add(line.split()[1].strip('"'))
    outdir = os.path.join(args.out, "final")
    os.makedirs(outdir, exist_ok=True)
    rows = []
    for fname, parts, patch in FINAL:
        patch_path = os.path.join(args.seleno_dir, patch) if patch else None
        seleno = {re.search(r'transcript_id "?([^";]+)', l).group(1) for l in open(patch_path)} if patch else set()
        seleno_tx = {t.replace("_main_orf", "").replace("_second_orf", "") for t in seleno}
        path = os.path.join(outdir, fname)
        with open(path, "w") as fh:
            for key, suffix in parts:
                for tx in sorted(regions[key]):
                    if tx in sel and tx not in seleno_tx:
                        chrom, strand = tx_loc[tx]
                        for s, e in regions[key][tx]:
                            fh.write(f'{chrom}\tc02_rebuild\tCDS\t{s}\t{e}\t.\t{strand}\t.\t'
                                     f'gene_id "{tx_gene.get(tx, "NA")}"; transcript_id "{tx}{suffix}";\n')
            if patch_path:
                with open(patch_path) as ph:
                    fh.write(ph.read())
        new, ref = read_ref(path), read_ref(os.path.join(args.ref_dir, fname))
        rows.append((fname, len(ref), len(new), sum(1 for k in ref if new.get(k) == ref[k]),
                     len(set(ref) - set(new)), len(set(new) - set(ref))))
    with open(os.path.join(args.out, "final_vs_reference.tsv"), "w") as fh:
        fh.write("reference\tn_ref_entries\tn_rebuilt_entries\tidentical\tonly_in_reference\tonly_in_rebuild\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def write_derived(args, tx_gene, tx_loc, cds):
    """Inputs of selection_one_transcript_per_gene.Rmd that the original derived itself.

    3utrs_length  : "length transcript_id" per 3'UTR, from the FASTA length= field
    mrna_length, 5utr_length : summed exon / five_prime_UTR lengths per mRNA (GFF)
                    (true_negatives_set_pipeline: "generated from fasta").
    last_three_nt.gtf : last 3 nt of each CDS (pyranges spliced_subsequence(start=-3)
                    on the one-line-per-transcript CDS GTF, written with to_csv).
                    Start is written 0-based as in a pyranges data frame; the Rmd only
                    compares stop positions within a gene, so the base does not matter.
    """
    d = os.path.join(args.out, "derived")
    os.makedirs(d, exist_ok=True)
    _, lens = read_fasta(args.utr_fasta)
    with open(os.path.join(d, "3utrs_length"), "w") as fh:
        for tx, n in lens.items():
            fh.write(f"{n} {tx}\n")
    # mrna_length / 5utr_length: originally made from the FlyBase FASTA headers (length=);
    # rebuilt here as summed exon / five_prime_UTR lengths per mRNA from the same release's GFF
    exon_len, utr5_len = read_gff.lengths
    with open(os.path.join(d, "mrna_length"), "w") as fh:
        for tx in sorted(tx_gene):
            fh.write(f"{exon_len[tx]} {tx}\n")
    with open(os.path.join(d, "5utr_length"), "w") as fh:
        for tx in sorted(tx_gene):
            if utr5_len.get(tx):
                fh.write(f"{utr5_len[tx]} {tx}\n")
    with open(os.path.join(d, "last_three_nt.gtf"), "w") as fh:
        for tx in sorted(cds):
            chrom, strand = tx_loc[tx]
            total = sum(e - s + 1 for s, e in set(cds[tx]))
            for s, e in local_to_genome(cds[tx], strand, total - 2, total):
                fh.write(f"{chrom}\tFlyBase\tCDS\t{s - 1}\t{e}\t.\t{strand}\t.\t"
                         f"{tx_gene.get(tx, 'NA')}\t{tx}\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gff", required=True)
    p.add_argument("--utr-fasta", required=True)
    p.add_argument("--ref-dir", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--selection", help="one-transcript-per-gene table (column 2 = transcript_id)")
    p.add_argument("--seleno-dir", default="config/c02_selenoproteins")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)

    regions, tx_gene, tx_loc, log, cds = build(args)
    write_derived(args, tx_gene, tx_loc, cds)
    for key, reg in regions.items():
        write_gtf(os.path.join(args.out, f"{key}_all_transcripts.gtf"), reg, tx_gene, tx_loc)

    if args.selection:
        final_files(args, regions, tx_gene, tx_loc)

    R = args.ref_dir
    checks = [
        ("main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf", "main", "main_orf"),
        ("main_second_orf_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf", "main", "main_orf"),
        ("main_second_orf_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf", "second", "second_orf"),
        ("second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf", "second", "second_orf"),
        ("region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf", "main", "downstream_disk"),
        ("region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf", "main", "downstream_workbook"),
        ("114nt_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_selenoproteins.gtf", "main", "downstream_114nt"),
    ]
    rows = []
    for fname, kind, key in checks:
        r = compare(fname, read_ref(os.path.join(R, fname)), kind, regions[key])
        r["rebuilt_region"] = key
        rows.append(r)
    cols = ["reference", "kind", "rebuilt_region", "n_ref", "identical", "differ",
            "absent_in_rebuild", "examples_differ", "examples_absent"]
    with open(os.path.join(args.out, "comparison_vs_reference.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(os.path.join(args.out, "build_log.tsv"), "w") as fh:
        for k, v in sorted(log.items()):
            fh.write(f"{k}\t{v}\n")
        for k, v in regions.items():
            fh.write(f"n_transcripts_{k}\t{len(v)}\n")


if __name__ == "__main__":
    main()
