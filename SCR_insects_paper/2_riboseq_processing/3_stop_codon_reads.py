#!/usr/bin/env python
"""
C08 - Ribo-seq score components defined at the stop codons (composite score items xi, xii, xv).

1) Second-stop termination peak (item xv). FAITHFUL to peak_at_second_stop_all_genes.py: cross-sample
   mean of the raw per-nucleotide densities (no noise removal) of the SCR extension; last 12 nt (the 3 codons
   before the second stop + the stop codon); per-codon sums; fold change = max codon / mean of the other 3
   codons (if those are all 0, the raw peak value is stored, as originally). Transcripts restricted to the
   stop-codon annotation. Computed from C03a counts of the given mode (faithful -> must reproduce the
   original peak_at_second_stop_all_genes.txt).

2) Stop-spanning reads (items xi, xii), CORRECTED (decision S6; replaces pysam.reads_near_stop_for_all_genes.py,
   whose minus-strand handling and in-frame frame were wrong, OQ48):
     spanning = number of reads whose P-site lies at stop+1 ... stop+12 (transcript orientation; stop = first
                nt of the canonical stop codon); in-frame = P-site at stop+3, +6, +9, +12 (first nt of codons
                in the CDS frame; P-site convention verified: 97 % of CDSs peak at codon position 0).
     Raw (un-normalised) read counts per sample; the scoring stage averages them across samples (as originally).
     Mapping rules and samples identical to the corrected features (S3-S5). The window is built
     genomically and is only defined when the stop codon and the following 12 nt are contiguous (no intron);
     otherwise NA (counted in the log).
   Output format = the original SCR_supported_reads table (one row per sample x transcript, nt_in_stop = 0),
   so the scoring stage is unchanged.

Usage (project root, Plastid environment):
  PYTHONDONTWRITEBYTECODE=1 <bio_env>/bin/python -I workflow/scripts/c08_stop_metrics.py --mode corrected \
      --c03-dir results/common/corrected_processing/c03/all --bam-root <riboseq_data> --out results/common/corrected_processing/c08 [--workers 4] [--peak-only]
"""
import argparse, csv, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # -I removes the script dir from sys.path
from psite_offsets import load_corrections, read_offsets, apply_psite_mapping

ap = argparse.ArgumentParser()
ap.add_argument("--mode", choices=["faithful", "corrected"], required=True)
ap.add_argument("--c03-dir", required=True, help="C03a output (main gene set) of the same mode")
ap.add_argument("--out", required=True)
ap.add_argument("--bam-root")
ap.add_argument("--peak-only", action="store_true")
ap.add_argument("--workers", type=int, default=1)
ap.add_argument("--max-samples", type=int, default=0, help="testing only: limit number of samples")
ap.add_argument("--unique-only", action="store_true",
                help="keep only uniquely mapped reads (NH tag == 1) for the stop-spanning counts (OQ63 unique-only "
                     "variant). Off by default: existing runs are unchanged. Counts are raw, so no denominator applies")
ap.add_argument("--sample-scale", default="",
                help="optional TSV (project, sample, scale) applied to the C03a arrays of the second-stop peak before "
                     "the cross-sample mean (OQ63; c03_unique_library_sizes.py). Unset: output unchanged")
ap.add_argument("--stop-gtf", default="data/inputs/main_orf_stop_codon.gtf")
ap.add_argument("--offsets-dir", default="data/inputs/p_offsets")
ap.add_argument("--offset-corrections", default="config/p_offset_corrections.tsv")
ap.add_argument("--ext-gtf", default="data/inputs/curated_repo/genome_annotation_files/second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf")
a = ap.parse_args()
CORR = load_corrections(a.offset_corrections)
os.makedirs(a.out, exist_ok=True)
log = lambda *m: print(time.strftime("%H:%M:%S"), *m, file=sys.stderr, flush=True)

# ---------- stop-codon annotation (one stop per transcript; 3 are split over an exon boundary) ----------
stops = {}
for line in open(a.stop_gtf):
    f = line.rstrip("\n").split("\t")
    tid = f[8].split('transcript_id "')[1].split('"')[0].replace("_main_orf", "")
    stops.setdefault(tid, []).append((f[0], int(f[3]) - 1, int(f[4]), f[6]))   # 0-based half-open
log(f"stop codons: {len(stops)} transcripts")

# ---------- 1) second-stop peak from C03a counts ----------
def find_peak_index(coverage):
    coverage = np.array(coverage, dtype=float)
    coverage = coverage[:len(coverage) - (len(coverage) % 3)]
    codon_signal = coverage.reshape(-1, 3).sum(axis=1)
    i = int(np.argmax(codon_signal)); peak = codon_signal[i]
    other = np.delete(codon_signal, i)
    bg = np.mean(other) if len(other) > 0 else 0
    return i + 1, (peak if bg == 0 else peak / bg)

tx = pd.read_csv(os.path.join(a.c03_dir, "transcripts.tsv"), sep="\t")
smp = pd.read_csv(os.path.join(a.c03_dir, "samples.tsv"), sep="\t")
dirs = [os.path.join(a.c03_dir, "counts", f"{p}__{s}") for p, s in zip(smp.project, smp["sample"])]
scale_vec = None
if a.sample_scale:                       # OQ63: unique library size as the RPM denominator (see --sample-scale)
    sc = pd.read_csv(a.sample_scale, sep="\t")
    key = {(pr, sm): v for pr, sm, v in zip(sc.project, sc["sample"], sc.scale)}
    scale_vec = np.array([key[(pr, sm)] for pr, sm in zip(smp.project, smp["sample"])], dtype=float)
    log(f"sample scaling from {a.sample_scale}: {scale_vec.min():.4f}-{scale_vec.max():.4f}")
rows = []
for chunk, sub in tx.groupby("chunk", sort=True):
    data = [np.load(os.path.join(d, f"chunk_{chunk:03d}.npz")) for d in dirs]
    for tid in sub.transcript_id:
        if tid not in stops:
            continue
        m2 = np.vstack([z["second_" + tid] for z in data])
        if scale_vec is not None:
            m2 = m2 * scale_vec[:, None]
        mc = np.mean(m2, axis=0)
        if len(mc) >= 12:
            mc = mc[-12:]
            rows.append([tid, "NA", "NA"] if np.sum(mc) == 0 else [tid, *find_peak_index(mc)])
        else:
            rows.append([tid, "NA", "NA"])
pd.DataFrame(rows, columns=["transcript_id", "peak_index", "fold_change"]).to_csv(
    os.path.join(a.out, "peak_at_second_stop.txt"), sep="\t", index=False)
log(f"peak: {len(rows)} transcripts")
if a.peak_only or a.mode == "faithful":
    log("done (peak only)"); sys.exit(0)

# imported here: --peak-only works from the per-library counts and needs no plastid
from plastid import (BAMGenomeArray, VariableFivePrimeMapFactory, CenterMapFactory, SizeFilterFactory,
                     GenomicSegment, SegmentChain)

# ---------- 2) stop-spanning reads (corrected, S6) ----------
ext_start = {}   # genomic coordinate of the trimmed extension's first nt (transcript orientation), to check contiguity
for line in open(a.ext_gtf):
    f = line.rstrip("\n").split("\t")
    tid = f[8].split('transcript_id "')[1].split('"')[0].replace("_second_orf", "")
    s, e = int(f[3]) - 1, int(f[4])
    if f[6] == "+":
        ext_start[tid] = min(ext_start.get(tid, s), s)
    else:
        ext_start[tid] = max(ext_start.get(tid, e - 1), e - 1)
windows, skipped = {}, 0
for tid, segs in stops.items():
    if len(segs) != 1:
        skipped += 1; continue
    chrom, s, e, strand = segs[0]
    # trimmed extension starts 3 (stop) + 6 (trimmed) nt after the stop's first nt; require contiguity up to stop+12
    if strand == "+":
        if ext_start.get(tid) != s + 9: skipped += 1; continue
        windows[tid] = SegmentChain(GenomicSegment(chrom, s, s + 13, "+"))
    else:
        if ext_start.get(tid) != e - 1 - 9: skipped += 1; continue
        windows[tid] = SegmentChain(GenomicSegment(chrom, e - 13, e, "-"))
log(f"stop-read windows: {len(windows)}; not defined (split stop / intron within 12 nt / no extension): {skipped}")

def bam_path(project, sample):
    sub = "BAM_files_v2_reverse" if project == "Chen2017" else "BAM_files_v2"
    return os.path.join(a.bam_root, project, "fastq_links", sub, sample + ".bam")

def make_array(project, sample):            # corrected rules (S3, S4); raw counts (no normalisation)
    ga = BAMGenomeArray(bam_path(project, sample))
    if project == "Chen2017":
        ga.set_mapping(CenterMapFactory(nibble=12)); ga.add_filter("size", SizeFilterFactory(min=20, max=40))
    else:
        apply_psite_mapping(ga, read_offsets(a.offsets_dir, project, sample, "corrected", CORR), "corrected")  # S4 + OQ54
    if a.unique_only:                       # OQ63: drop multi-mapped reads and their secondary copies
        ga.add_filter("unique", lambda read: read.has_tag("NH") and read.get_tag("NH") == 1)
    return ga

INFRAME = [3, 6, 9, 12]
def one_sample(job):
    project, sample = job
    ga = make_array(project, sample)
    out = []
    for tid, ch in windows.items():
        c = np.asarray(ch.get_counts(ga))            # transcript orientation; index 0 = first nt of the stop codon
        out.append((project, sample, tid + "_main_orf", c[1:13].sum(), c[INFRAME].sum()))
    del ga
    log(f"{project} {sample} done")
    return out

jobs = list(zip(smp.project, smp["sample"]))
if a.max_samples: jobs = jobs[:a.max_samples]
if a.workers > 1:
    from multiprocessing import Pool
    with Pool(a.workers) as pool:
        res = pool.map(one_sample, jobs, chunksize=1)
else:
    res = [one_sample(j) for j in jobs]
with open(os.path.join(a.out, "SCR_supported_reads_all_genes.tsv"), "w") as f:
    f.write("project_name\tsample_name\tcds_id\tstop_codon\tnt_in_stop\tsecond_orf_reads_spanning_stop_codon\tsecond_orf_reads_spanning_stop_codon_in_frame\n")
    for r in res:
        for p, s, cid, tot, inf in r:
            f.write(f"{p}\t{s}\t{cid}\tNA\t0\t{tot}\t{inf}\n")
log("done")
