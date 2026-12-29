#!/usr/bin/env python
"""
C03a - Per-nucleotide Ribo-seq densities per transcript region and sample.

Biological purpose
    For every gene (one representative transcript), count ribosome footprints at nucleotide resolution in
    three regions: canonical CDS (trimmed 18 nt at 5', 15 nt at 3' = stop + 4 codons), SCR extension
    (first 6 nt trimmed; ends with the second stop) and the negative-control region downstream of the
    second stop. Counts are P-site-assigned (or centre-mapped for RNase T1 data) and normalised to reads
    per million mapped reads of each library.

Replaces numpy_array_for_all_genes_for_frame.py / numpy_array_for_all_genes_only_good_datasets_true_negatives.py.
Differences in IMPLEMENTATION only (not in results): each BAM is opened once and all transcripts are
quantified in one pass; region annotations are loaded once; no temporary GTFs are written; outputs are
compact per-sample chunk files instead of one 10-GB pickled object array.

Modes (docs/DECISIONS.md S3-S5)
    faithful   original behaviour, used to VALIDATE the reimplementation against the published features:
               - non-Chen: VariableFivePrimeMapFactory from the offset file INCLUDING its `default` row
                 (Plastid then maps all read lengths; lengths 28-35 use their curated offsets)
               - Chen2017: CenterMapFactory(nibble=12); SizeFilter 33-34 nt for --gene-set all,
                 no size filter for --gene-set ultrastop
               - 80 QC-passing samples
    corrected  approved corrections:
               - non-Chen: only the curated per-length offsets 28-35 nt (no default)   [S4]
               - Chen2017: CenterMapFactory(nibble=12) + SizeFilter 20-40 nt, all gene classes   [S3]
               - duplicated libraries removed (config/excluded_duplicate_samples.tsv) -> 76 samples  [S5]
    In both modes normalisation = Plastid set_normalize(True): counts / all mapped alignments in the BAM
    index x 1e6 (filters are NOT applied to the total; Plastid 0.5.1 BAMGenomeArray.reset_sum).

Usage (project root; run with the Plastid environment, read-only on BAMs):
    PYTHONDONTWRITEBYTECODE=1 <bio_env>/bin/python -I workflow/scripts/c03a_quantify_regions.py \
        --bam-root <riboseq_data> --mode faithful --gene-set all --out results/common/original_processing/c03/all \
        [--transcripts list.txt] [--chunk-size 500]
Outputs (in --out):
    transcripts.tsv                          transcript order, region lengths, chunk assignment
    samples.tsv                              samples, mapping rule, normalisation total
    counts/<project>__<sample>/chunk_NNN.npz arrays main_<tid>, second_<tid>, downstream_<tid> (float64)
"""
import argparse, csv, os, sys, time
import numpy as np
from plastid import (BAMGenomeArray, GTF2_TranscriptAssembler, VariableFivePrimeMapFactory,
                     CenterMapFactory, SizeFilterFactory)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # -I removes the script dir from sys.path
from psite_offsets import load_corrections, read_offsets, apply_psite_mapping

ap = argparse.ArgumentParser()
ap.add_argument("--bam-root", required=True)
ap.add_argument("--mode", choices=["faithful", "corrected"], required=True)
ap.add_argument("--gene-set", choices=["all", "ultrastop"], required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--transcripts", help="optional file with transcript IDs to restrict to (testing)")
ap.add_argument("--chunk-size", type=int, default=500)
ap.add_argument("--workers", type=int, default=1, help="samples processed in parallel (one BAM per worker)")
ap.add_argument("--samples", default="data/inputs/p_offset_per_sample.tsv")
ap.add_argument("--projects", default="data/inputs/project_count.txt")
ap.add_argument("--offsets-dir", default="data/inputs/p_offsets")
ap.add_argument("--duplicates", default="config/excluded_duplicate_samples.tsv")
ap.add_argument("--offset-corrections", default="config/p_offset_corrections.tsv")
ap.add_argument("--annot-dir", default="data/inputs/curated_repo/genome_annotation_files")
ap.add_argument("--unique-only", action="store_true",
                help="keep only uniquely mapped reads (NH tag == 1), as featureCounts does by default (OQ63; user-approved option 2026-12-02). Off by default: published and existing corrected runs are unchanged. Normalisation total is not affected (Plastid index total)")
a = ap.parse_args()
CORR = load_corrections(a.offset_corrections)
log = lambda *m: print(time.strftime("%H:%M:%S"), *m, file=sys.stderr, flush=True)

GTF = {  # region annotations (curated copies, identical names to those used originally)
    "all": dict(main="main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf",
                second="second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf",
                downstream="region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf"),
    "ultrastop": dict(main="main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf",
                      second="true_negatives_second_orf_6_5utr_0_3utr_one_transcript_per_gene.gtf",
                      downstream="region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_true_negatives.gtf"),
}[a.gene_set]

# ---- samples -----------------------------------------------------------------------------------------
projects = [l.strip() for l in open(a.projects) if l.strip()]
excluded = set()
if a.mode == "corrected":
    with open(a.duplicates) as f:
        excluded = {(r["project"], r["sample"]) for r in csv.DictReader(f, delimiter="\t")}
samples = []
with open(a.samples) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        key = (r["Project_name"], r["Custom file name"])
        if key[0] in projects and r["Library type"] == "ribo" and "1" in str(r["metagene_QC"]) and key not in excluded:
            samples.append(key)
log(f"{len(samples)} samples ({a.mode}); excluded duplicates: {len(excluded)}")

def bam_path(project, sample):
    sub = "BAM_files_v2_reverse" if project == "Chen2017" else "BAM_files_v2"
    return os.path.join(a.bam_root, project, "fastq_links", sub, sample + ".bam")

def make_array(project, sample):
    ga = BAMGenomeArray(bam_path(project, sample))
    if project == "Chen2017":                      # RNase T1: no clear P-site offset -> centre mapping
        ga.set_mapping(CenterMapFactory(nibble=12))
        if a.mode == "corrected":
            ga.add_filter("size", SizeFilterFactory(min=20, max=40)); rule = "center12_20-40"
        elif a.gene_set == "all":
            ga.add_filter("size", SizeFilterFactory(min=33, max=34)); rule = "center12_33-34"
        else:
            rule = "center12_all_lengths"
    else:
        off = read_offsets(a.offsets_dir, project, sample, a.mode, CORR)   # corrected: S4 + OQ54 corrections
        rule = apply_psite_mapping(ga, off, a.mode)
    if a.unique_only:                              # OQ63: drop multi-mapped reads and their secondary copies
        ga.add_filter("unique", lambda read: read.has_tag("NH") and read.get_tag("NH") == 1)
        rule += "+NH1"
    ga.set_normalize(True)
    return ga, rule

# ---- regions -----------------------------------------------------------------------------------------
def load_regions(fn, suffix):
    regions = {}
    for tx in GTF2_TranscriptAssembler(open(os.path.join(a.annot_dir, fn))):
        tid = tx.get_name()
        if suffix and tid.endswith(suffix):
            tid = tid[: -len(suffix)]
        regions[tid] = tx.get_cds()
    return regions
main = load_regions(GTF["main"], "_main_orf")
second = load_regions(GTF["second"], "_second_orf")
down = load_regions(GTF["downstream"], "")
# transcript universe = transcripts of the downstream-region annotation having all three regions (as originally)
tids = sorted(t for t in down if t in main and t in second)
missing = sorted(t for t in down if not (t in main and t in second))
if a.transcripts:
    want = {l.strip() for l in open(a.transcripts) if l.strip()}
    tids = [t for t in tids if t in want]
log(f"transcripts: {len(tids)} with three regions; {len(missing)} without (skipped, as originally)")

os.makedirs(os.path.join(a.out, "counts"), exist_ok=True)
chunks = [tids[i:i + a.chunk_size] for i in range(0, len(tids), a.chunk_size)]
with open(os.path.join(a.out, "transcripts.tsv"), "w") as f:
    f.write("transcript_id\tchunk\tlen_main\tlen_second\tlen_downstream\n")
    for c, ch in enumerate(chunks):
        for t in ch:
            f.write(f"{t}\t{c}\t{main[t].length}\t{second[t].length}\t{down[t].length}\n")
with open(os.path.join(a.out, "transcripts_without_three_regions.txt"), "w") as f:
    f.write("\n".join(missing) + "\n")

# ---- quantification: one BAM per task; samples are independent, so they can run in parallel ------------
def sample_complete(d):
    """Restart support: a sample is complete if it has a .done marker, or (runs started before markers existed)
    all chunk files are present and loadable."""
    files = [os.path.join(d, f"chunk_{c:03d}.npz") for c in range(len(chunks))]
    if not all(os.path.exists(f) for f in files):
        return False
    if os.path.exists(os.path.join(d, ".done")):        # marker written only after all chunks were saved
        return True
    try:
        for f in files:
            with np.load(f) as z:
                n = len(z.files)
            if n == 0:
                return False
        # the last chunk must contain all its transcripts x 3 regions
        with np.load(files[-1]) as z:
            return len(z.files) == 3 * len(chunks[-1])
    except Exception:
        return False

def process_sample(job):
    k, (project, sample) = job
    t0 = time.time()
    d = os.path.join(a.out, "counts", f"{project}__{sample}")
    if sample_complete(d):
        ga, rule = make_array(project, sample)          # cheap: only needed for the rule and the index total
        total = ga.sum(); del ga
        open(os.path.join(d, ".done"), "w").write(f"{rule}\t{total}\n")
        log(f"[{k}/{len(samples)}] {project} {sample} already complete - skipped")
        return project, sample, rule, total
    ga, rule = make_array(project, sample)
    total = ga.sum()
    os.makedirs(d, exist_ok=True)
    for c, ch in enumerate(chunks):
        arr = {}
        for t in ch:
            arr["main_" + t] = np.asarray(main[t].get_counts(ga), dtype=np.float64)
            arr["second_" + t] = np.asarray(second[t].get_counts(ga), dtype=np.float64)
            arr["downstream_" + t] = np.asarray(down[t].get_counts(ga), dtype=np.float64)
        np.savez_compressed(os.path.join(d, f"chunk_{c:03d}.npz"), **arr)
    del ga
    open(os.path.join(d, ".done"), "w").write(f"{rule}\t{total}\n")   # written only after all chunks
    log(f"[{k}/{len(samples)}] {project} {sample} ({rule}) {time.time() - t0:.1f}s")
    return project, sample, rule, total

jobs = list(enumerate(samples, 1))
if a.workers > 1:
    from multiprocessing import Pool
    with Pool(a.workers) as pool:
        done = pool.map(process_sample, jobs, chunksize=1)
else:
    done = [process_sample(j) for j in jobs]
with open(os.path.join(a.out, "samples.tsv"), "w") as fs:
    fs.write("project\tsample\tmapping_rule\tmapped_alignments_in_index\n")
    for project, sample, rule, total in done:          # written in input order regardless of worker timing
        fs.write(f"{project}\t{sample}\t{rule}\t{total}\n")
log("done")
