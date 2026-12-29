#!/usr/bin/env python
"""
C10 - Aggregated Ribo-seq profiles around start, first stop and second stop (Figure 1F).

Biological purpose
    Average ribosome density along fixed windows for gene groups (tiers 1-2, tiers 3-4, ultrastop, nSCR).
    Readthrough genes should show more density after the first stop and a termination peak before the
    second stop.

Port of custom_metagene_for_paper_numpy.py (per-transcript mean of library-normalised P-site coverage across
samples, whole-transcript annotation, genes with 3'UTR >= 30 nt) and of
custom_metagene_analysis_version2_post_rpocessing_wiht_region_after_stop_ribo_with_replicates.py (windows,
gene groups, 5 % trimmed mean across genes). Implementation difference only: per sample, just the five windows
are kept (window of the cross-sample mean = cross-sample mean of the window), so results are identical while
avoiding whole-transcript tables.

Windows (transcript orientation; annotation CDS includes the stop codon; ext = extension length from
three_prime_utr_extensions_Jungreis2016.gff):
    UTR5  : last 24 nt of 5'UTR + first 24 nt of CDS  (needs 5'UTR >= 24, CDS >= 24, ext known)   positions -24..23
    CDS   : last 30 nt of CDS ("30 nt before 1st stop")                                            -30..-1
    UTR3_first : first 30 nt of 3'UTR ("30 nt after 1st stop")                                     1..30
    UTR3_last  : 3'UTR[ext-24 : ext] ("24 nt before 2nd stop"; needs full 24 nt)                   -24..-1
    region_after_stop : 3'UTR[ext : ext+30] ("30 nt after 2nd stop"; needs len(3'UTR) > ext+30)    1..30
Modes: faithful (original mapping: non-Chen offsets incl. `default`; Chen centre-12 + 28-35 nt; 80 samples)
       corrected (S3-S5: non-Chen 28-35 nt only; Chen centre-12 + 20-40 nt; 76 samples).
Gene groups (as originally): high = score >= 8, low = score < 8 (scored table), ultra = all transcripts of the
ultrastop feature table, nonrt = ML feature-table transcripts with natural extension length >= 30 minus the others.

Usage:
  quantify : PYTHONDONTWRITEBYTECODE=1 <bio_env>/bin/python -I c10_metagene.py quantify --mode faithful --bam-root <...> --out results/common/original_processing/c10 [--workers 4]
  aggregate: ... c10_metagene.py aggregate --in results/common/original_processing/c10 --scored <scored_candidates_T3.tsv> \
                 --feature-table <c05 feature_table.tsv> --ultrastop <ultrastop features> --out <dir> --label ribo
"""
import argparse, csv, os, sys, time
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
q = sub.add_parser("quantify")
q.add_argument("--mode", choices=["faithful", "corrected"], required=True)
q.add_argument("--bam-root", required=True); q.add_argument("--out", required=True)
q.add_argument("--workers", type=int, default=1); q.add_argument("--max-transcripts", type=int, default=0)
q.add_argument("--max-samples", type=int, default=0)
q.add_argument("--gtf", default="1_input_data/source/data/inputs/figures/main_orf_CDS_UTR_appris_selected_one_transcript_per_gene_corrected_suitable_for_metagene.gtf")
q.add_argument("--ext-gff", default="")   # optional; not part of the release
q.add_argument("--samples", default="1_input_data/source/data/inputs/p_offset_per_sample.tsv"); q.add_argument("--projects", default="1_input_data/source/data/inputs/project_count.txt")
q.add_argument("--offset-corrections", default="1_input_data/source/config/p_offset_corrections.tsv")
q.add_argument("--offsets-dir", default="0_upstream_processing/riboseq_reads/p_offsets"); q.add_argument("--duplicates", default="1_input_data/source/config/excluded_duplicate_samples.tsv")
q.add_argument("--unique-only", action="store_true",
               help="keep only uniquely mapped reads (NH == 1), as c03a/c08 --unique-only (OQ63/S24, V06). Off by default")
q.add_argument("--sample-scale", default="",
               help="TSV project/sample/scale (unique_library_sizes.tsv): multiply each library's normalised arrays by "
                    "scale = index total / unique alignments, i.e. per million UNIQUE alignments (as c03b/c08). Off by default")
q.add_argument("--full-profiles", action="store_true",
               help="also store the FULL per-nt profile of every transcript (5'UTR|CDS|3'UTR incl. extension), sparse, "
                    "as <project>__<sample>.full.npz (idx, val) + layout.tsv, so region/CDS/TE counts need no further "
                    "BAM pass (V06 single-pass design). The window .npz are unchanged. Off by default")
q.add_argument("--exclude-projects", dest="q_exclude", default="", help="comma-separated projects not quantified (V06: Chen2017)")
g = sub.add_parser("aggregate")
g.add_argument("--in", dest="indir", required=True); g.add_argument("--scored", required=True)
g.add_argument("--feature-table", required=True); g.add_argument("--ultrastop", required=True)
g.add_argument("--out", required=True); g.add_argument("--label", default="ribo")
g.add_argument("--exclude-projects", default="",
               help="comma-separated projects left out of the cross-sample mean. The published Fig 1F tables "
                    "(Feb 2026 run) averaged 71 samples WITHOUT Chen2017 (OQ53, verified exactly)")
a = ap.parse_args()
log = lambda *m: print(time.strftime("%H:%M:%S"), *m, file=sys.stderr, flush=True)
WIN = {"UTR5": 48, "CDS": 30, "UTR3_first": 30, "UTR3_last": 24, "region_after_stop": 30}

def ext_lengths(path):
    L = {}
    for line in open(path):
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9: continue
        tid = c[8].split(";")[0]
        L[tid] = L.get(tid, 0) + int(c[4]) - int(c[3]) + 1
    return L

# ============================== quantify ==============================
if a.cmd == "quantify":
    from plastid import BAMGenomeArray, GTF2_TranscriptAssembler, VariableFivePrimeMapFactory, CenterMapFactory, SizeFilterFactory
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # -I removes the script dir from sys.path
    from psite_offsets import load_corrections, read_offsets, apply_psite_mapping
    CORR = load_corrections(a.offset_corrections)
    os.makedirs(a.out, exist_ok=True)
    txs = list(GTF2_TranscriptAssembler(open(a.gtf)))
    if a.max_transcripts: txs = txs[:a.max_transcripts]
    ext = ext_lengths(a.ext_gff)
    tids = [t.get_name() for t in txs]
    regs = [(t.get_cds(), t.get_utr3(), t.get_utr5()) for t in txs]
    pd.DataFrame({"transcript_id": tids, "ext_len": [ext.get(t, -1) for t in tids]}).to_csv(os.path.join(a.out, "transcripts.tsv"), sep="\t", index=False)
    projects = [l.strip() for l in open(a.projects) if l.strip()]
    excluded = set()
    if a.mode == "corrected":
        excluded = {(r["project"], r["sample"]) for r in csv.DictReader(open(a.duplicates), delimiter="\t")}
    samples = [(r["Project_name"], r["Custom file name"]) for r in csv.DictReader(open(a.samples), delimiter="\t")
               if r["Project_name"] in projects and r["Library type"] == "ribo" and "1" in str(r["metagene_QC"])
               and (r["Project_name"], r["Custom file name"]) not in excluded]
    samples = [x for x in samples if x[0] not in set(p for p in a.q_exclude.split(",") if p)]
    SCALE = {}
    if a.sample_scale:
        SCALE = {(r["project"], r["sample"]): float(r["scale"]) for r in csv.DictReader(open(a.sample_scale), delimiter="\t")}
        assert all(x in SCALE for x in samples), "sample missing from --sample-scale"
    if a.max_samples: samples = samples[:a.max_samples]
    log(f"unique_only={a.unique_only} sample_scale={bool(SCALE)} full_profiles={a.full_profiles}")
    LENS = [tuple(r.length if r is not None else 0 for r in (u5, cds, u3)) for cds, u3, u5 in regs]
    if a.full_profiles:
        tot = np.array([sum(x) for x in LENS]); off = np.concatenate([[0], np.cumsum(tot)[:-1]])
        pd.DataFrame({"transcript_id": tids, "utr5_len": [x[0] for x in LENS], "cds_len": [x[1] for x in LENS],
                      "utr3_len": [x[2] for x in LENS], "ext_len": [ext.get(t, -1) for t in tids], "offset": off}
                     ).to_csv(os.path.join(a.out, "layout.tsv"), sep="\t", index=False)
    log(f"{len(tids)} transcripts, {len(samples)} samples ({a.mode})")

    def make_array(project, sample):
        sub_ = "BAM_files_v2_reverse" if project == "Chen2017" else "BAM_files_v2"
        ga = BAMGenomeArray(os.path.join(a.bam_root, project, "fastq_links", sub_, sample + ".bam"))
        if project == "Chen2017":
            lo, hi = (28, 35) if a.mode == "faithful" else (20, 40)
            ga.add_filter("size", SizeFilterFactory(min=lo, max=hi)); ga.set_mapping(CenterMapFactory(nibble=12))
        else:
            apply_psite_mapping(ga, read_offsets(a.offsets_dir, project, sample, a.mode, CORR), a.mode)  # corrected: S4 + OQ54
        if a.unique_only:
            ga.add_filter("unique", lambda read: read.has_tag("NH") and read.get_tag("NH") == 1)
        ga.set_normalize(True)
        return ga

    def one(job):
        project, sample = job
        f = os.path.join(a.out, f"{project}__{sample}.npz")
        if os.path.exists(f): log(f"{project} {sample} exists - skipped"); return
        t0 = time.time(); ga = make_array(project, sample)
        M = {k: np.full((len(tids), n), np.nan) for k, n in WIN.items()}
        IDX, VAL, pos = [], [], 0
        for i, (tid, (cds, u3, u5)) in enumerate(zip(tids, regs)):
            c = np.asarray(cds.get_counts(ga), float) if cds is not None and cds.length > 0 else np.zeros(0)
            t3 = np.asarray(u3.get_counts(ga), float) if u3 is not None and u3.length > 0 else np.zeros(0)
            t5 = np.asarray(u5.get_counts(ga), float) if u5 is not None and u5.length > 0 else np.zeros(0)
            e = ext.get(tid, -1)
            if a.full_profiles:
                v = np.concatenate([t5, c, t3]); nz = np.flatnonzero(v)
                IDX.append(nz + pos); VAL.append(v[nz]); pos += len(v)
            if len(t5) >= 24 and len(c) >= 24 and e >= 0: M["UTR5"][i] = np.concatenate([t5[-24:], c[:24]])
            if len(c) >= 30: M["CDS"][i] = c[-30:]
            if len(t3) >= 30: M["UTR3_first"][i] = t3[:30]
            if e >= 24 and len(t3) >= e: M["UTR3_last"][i] = t3[e - 24:e]
            if e >= 0 and len(t3) > e + 30: M["region_after_stop"][i] = t3[e:e + 30]
        if SCALE: M = {k: v * SCALE[(project, sample)] for k, v in M.items()}
        if a.full_profiles:
            ff = os.path.join(a.out, f"{project}__{sample}.full")
            val = np.concatenate(VAL) * (SCALE[(project, sample)] if SCALE else 1.0)
            np.savez_compressed(ff + ".tmp.npz", idx=np.concatenate(IDX).astype(np.int64), val=val, n=np.int64(pos))
            os.replace(ff + ".tmp.npz", ff + ".npz")
        np.savez_compressed(f + ".tmp.npz", **M); os.replace(f + ".tmp.npz", f)
        log(f"{project} {sample} {time.time() - t0:.0f}s")
    if a.workers > 1:
        from multiprocessing import Pool
        with Pool(a.workers) as p: p.map(one, samples, chunksize=1)
    else:
        for s in samples: one(s)
    pd.DataFrame(samples, columns=["project", "sample"]).to_csv(os.path.join(a.out, "samples.tsv"), sep="\t", index=False)
    log("quantify done")

# ============================== aggregate ==============================
else:
    from scipy.stats import trim_mean
    os.makedirs(a.out, exist_ok=True)
    tx = pd.read_csv(os.path.join(a.indir, "transcripts.tsv"), sep="\t")
    smp = pd.read_csv(os.path.join(a.indir, "samples.tsv"), sep="\t")
    smp = smp[~smp.project.isin([x for x in a.exclude_projects.split(",") if x])]
    log(f"aggregating {len(smp)} samples")
    files = [os.path.join(a.indir, f"{p}__{s}.npz") for p, s in zip(smp.project, smp["sample"])]
    mean = {}
    for k in WIN:                                   # cross-sample mean per transcript (as originally)
        acc = None
        for f in files:
            with np.load(f) as z:
                acc = z[k] if acc is None else acc + z[k]
        mean[k] = acc / len(files)
    scored = pd.read_csv(a.scored, sep="\t")
    allf = pd.read_csv(a.feature_table, sep="\t"); allf = allf[allf["length"] >= 30]
    ultra = set(pd.read_csv(a.ultrastop, sep="\t")["transcript_id"].astype(str))
    # tiers 1-2 vs 3-4 (published 15-point score: score >= 8 == tiers 1-2; revised R2 score: use the tier labels)
    t12 = scored.tier_group.astype(str).isin(["tier1", "tier2"])
    high = set(scored.loc[t12, "transcript_id"].astype(str))
    low = set(scored.loc[~t12, "transcript_id"].astype(str))
    nonrt = set(allf["transcript_id"].astype(str)) - (high | low | ultra)
    groups = {"high_set": high, "low_set": low, "ultra_set": ultra, "nonrt_set": nonrt}
    pos = {"UTR5": np.arange(-24, 24), "CDS": np.arange(-30, 0), "UTR3_first": np.arange(1, 31),
           "UTR3_last": np.arange(-24, 0), "region_after_stop": np.arange(1, 31)}
    names = {"UTR5": "UTR5_coverage", "CDS": "CDS_coverage", "UTR3_first": "UTR3_first_coverage",
             "UTR3_last": "UTR3_last_coverage", "region_after_stop": "region_after_stop"}
    ids = tx.transcript_id.astype(str).values
    counts = []
    for k in WIN:
        out = {"position": pos[k]}
        for gname, gset in groups.items():
            sel = np.isin(ids, list(gset))
            m = mean[k][sel]
            if k == "UTR5":
                m = m[~np.isnan(m).any(axis=1)]                 # common ids with full 5'UTR and CDS windows
            else:
                m = m[~np.isnan(m).any(axis=1)]
            out[gname] = trim_mean(m, 0.05, axis=0) if m.shape[0] > 0 else np.zeros(WIN[k])
            counts.append((k, gname, m.shape[0]))
        pd.DataFrame(out).to_csv(os.path.join(a.out, f"{a.label}_{names[k]}_by_replicate_all.tsv"), sep="\t", index=False)
    pd.DataFrame(counts, columns=["window", "group", "n_transcripts"]).to_csv(os.path.join(a.out, "group_sizes.tsv"), sep="\t", index=False)
    log("aggregate done")
