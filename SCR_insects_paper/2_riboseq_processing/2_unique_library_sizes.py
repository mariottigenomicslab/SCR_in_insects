#!/usr/bin/env python
"""
Library sizes restricted to uniquely mapped alignments (NH == 1), for the OQ63 unique-only variant.

Why
    Plastid normalises to "reads per million" with BAMGenomeArray.sum(), which is the BAM index total and is NOT
    affected by the NH == 1 read filter of c03a (--unique-only). The unique-only densities are therefore divided by
    an all-alignment denominator, i.e. deflated by the library's multi-mapping fraction. This script counts the
    NH == 1 alignments per library so that the denominator can be made consistent (user decision 2026-12-02);
    c03b/c08 apply the per-sample factor index_total / unique_alignments (--sample-scale).

Reads   the BAMs listed in <c03-dir>/samples.tsv (read-only); writes one TSV. One full pass per BAM.
Usage   PYTHONDONTWRITEBYTECODE=1 <bio_env>/bin/python -I workflow/scripts/c03_unique_library_sizes.py \
            --c03-dir results/sensitivity/OQ63_unique_reads/c03/all --bam-root <riboseq_data> \
            --out results/sensitivity/OQ63_unique_reads/unique_library_sizes.tsv [--workers 4]
"""
import argparse, os, sys, time
import pandas as pd, pysam

ap = argparse.ArgumentParser()
ap.add_argument("--c03-dir", required=True)
ap.add_argument("--bam-root", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--workers", type=int, default=1)
a = ap.parse_args()
log = lambda *m: print(time.strftime("%H:%M:%S"), *m, file=sys.stderr, flush=True)

def bam_path(project, sample):
    sub = "BAM_files_v2_reverse" if project == "Chen2017" else "BAM_files_v2"
    return os.path.join(a.bam_root, project, "fastq_links", sub, sample + ".bam")

def one(job):
    k, project, sample = job
    t0 = time.time(); bam = bam_path(project, sample)
    with pysam.AlignmentFile(bam, "rb") as f:
        total = f.mapped                                    # == BAMGenomeArray.sum() (index total)
    uniq = int(pysam.view("-c", "-F", "4", "-d", "NH:1", bam).strip())
    log(f"[{k}] {project} {sample}: total {total}, unique {uniq} ({100 * uniq / total:.2f} %), {time.time() - t0:.0f}s")
    return project, sample, total, uniq

smp = pd.read_csv(os.path.join(a.c03_dir, "samples.tsv"), sep="\t")
jobs = [(i, p, s) for i, (p, s) in enumerate(zip(smp.project, smp["sample"]), 1)]
log(f"{len(jobs)} libraries, {a.workers} workers")
if a.workers > 1:
    from multiprocessing import Pool
    with Pool(a.workers) as pool:
        res = pool.map(one, jobs, chunksize=1)
else:
    res = [one(j) for j in jobs]
d = pd.DataFrame(res, columns=["project", "sample", "mapped_alignments_in_index", "unique_alignments"])
d["scale"] = d.mapped_alignments_in_index / d.unique_alignments
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
d.to_csv(a.out, sep="\t", index=False, float_format="%.10f")
log("done:", a.out, f"scale {d.scale.min():.4f}-{d.scale.max():.4f} (median {d.scale.median():.4f})")
