#!/usr/bin/env python
"""
C03b - Cross-sample aggregation, noise removal and per-region Ribo-seq statistics (ML features).

Biological purpose
    Single Ribo-seq libraries are too sparse to see readthrough reliably, so densities are averaged across
    samples per nucleotide. Averaging can amplify isolated technical spikes, which are removed first.
    The resulting profiles are summarised (mean density, % covered, Gini, stop-proximal densities) and
    become the machine-learning features (C05).

FAITHFUL PORT of noise_correction_for_phasing_without_gini_correction.py (curated repo). The code's actual
definitions are kept on purpose even where the Methods text differs (docs/analyses/C03_aggregation_noise.md
section 2; OQ45):
  * position flag: |Z_pos| > 2 (two-sided), Z over positions of the cross-sample mean profile
  * sample-level Z: per sample, standardised against that sample's own mean/sd over positions
  * position flagged in >1 sample -> remove the whole codon; in exactly 1 sample -> drop that sample
    from all three regions of the transcript (sample set accumulates across regions, as originally)
  * stop-proximal features from the PRE-noise-removal mean profile; per codon = max of its 3 nt
  * MAD/skew/kurtosis/flatness: computed on the (always empty) output of smoothing_average(), as originally
Sequence-context columns (stop_codon ... GC_content_CDS) are not ML features and need files outside the
project; they are written as NA.

Usage: PYTHONDONTWRITEBYTECODE=1 <bio_env>/bin/python -I workflow/scripts/c03b_noise_features.py \
           --in results/common/original_processing/c03/all --out results/common/original_processing/c03/all/features.tsv
"""
import argparse, csv, os, sys, warnings
import numpy, pandas as pd
from scipy.stats import kurtosis, skew, variation

ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="indir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--conserved", default="data/inputs/curated_repo/tables/flybase_scr_genes_converted_to_old_version.tsv")
ap.add_argument("--tx2gene", default="data/inputs/curated_repo/tables/CDS_transcriptID_geneID_gene_symbol_length_Jungreis2016.tsv")
ap.add_argument("--sample-scale", default="",
                help="optional TSV (project, sample, scale) applied to each sample's arrays before aggregation "
                     "(OQ63 unique-only variant: scale = index_total / NH==1 alignments, so the RPM denominator is the "
                     "unique library size; c03_unique_library_sizes.py). Unset: no scaling, output unchanged")
ap.add_argument("--scr-status-not-conserved", default="",
                help="comma-separated gene IDs labelled SCR_status NO despite being in the current conserved list "
                     "(faithful mode: genes added to the list after the original Nov-2023 feature run, e.g. FBgn0020251 sfl)")
a = ap.parse_args()
warnings.filterwarnings("ignore")   # numpy warnings from the (faithfully kept) empty smoothing vector

# ---------------- original helper functions (verbatim logic) ----------------
def smoothing_average(counts, window):
    smoothing_values = []
    for i in range(len(counts) - window + 1, window):          # original: loop normally never executes
        counts_window = counts[i: i + window]
        mean_window = numpy.mean(counts_window, axis=0)
        smoothing_values[i: i + window] = [mean_window] * min(window, len(counts))
    return smoothing_values

def artifact_positions_search(m):
    mean_coverage = numpy.mean(m, axis=0)
    z = (mean_coverage - numpy.mean(mean_coverage)) / numpy.std(mean_coverage)
    return numpy.where(numpy.abs(z) > 2)[0]

def artifact_positions_zscore(m, pos):
    out = []
    for row in m:
        z = (row - numpy.mean(row)) / numpy.std(row)
        out.append(z[pos])
    return numpy.vstack(out)

def exclude_codon(_unused, artifacts_to_exclude):
    idx = []
    for e in artifacts_to_exclude:
        c = e // 3
        idx.extend(range(c * 3, c * 3 + 3))
    return idx

def noise_correction_first(regions, transcript_id, SCR_status, stats):
    """regions: dict region -> (samples x length) array, in order main_orf, second_orf, downstream_second."""
    set_of_samples_to_exclude = []
    dic_arrays, dic_last4, dic_last12 = {}, {}, {}
    filtered_coverage = None
    for region in ("main_orf", "second_orf", "downstream_second"):
        m = regions[region]
        mean_coverage = numpy.mean(m, axis=0)
        if numpy.sum(mean_coverage) == 0:
            row = [transcript_id, region, 0, len(mean_coverage) - 1, 0, 0] + ["NA"] * 9 + [SCR_status, "NA", "NA"]
            row += ["NA"] * 5 + ["NA"] + ["NA"] * 4 + ["NA"] * 12 + ["NA"] * 6
            stats.append(row)
            continue
        if len(mean_coverage) >= 15:
            L = len(mean_coverage)
            last4 = [max(mean_coverage[L - 6:L - 3]), max(mean_coverage[L - 9:L - 6]),
                     max(mean_coverage[L - 12:L - 9]), max(mean_coverage[L - 15:L - 12])]
            last12 = [mean_coverage[i] for i in range(L - 12, L)]
        else:
            last4, last12 = ["NA"] * 4, ["NA"] * 12
        dic_last4[region], dic_last12[region] = last4, last12
        pos = artifact_positions_search(m)
        if len(pos) == 0:
            filtered_coverage = m
        else:
            zs = artifact_positions_zscore(m, pos)
            n_with = numpy.sum(abs(zs) > 2, axis=0)
            to_excl = pos[numpy.where(n_with > 1)[0]]
            codons = exclude_codon(None, to_excl)
            one_sample = numpy.where(n_with == 1)[0]
            if len(one_sample) == 0:
                filtered_coverage = numpy.delete(m, codons, axis=1)
            else:
                for i_pos in one_sample:
                    set_of_samples_to_exclude.extend(numpy.where(abs(zs[:, i_pos]) > 2)[0])
                    filtered_coverage = numpy.delete(m, codons, axis=1)
            set_of_samples_to_exclude = list(set(set_of_samples_to_exclude))
        dic_arrays[region] = filtered_coverage
    return dic_arrays, set_of_samples_to_exclude, dic_last4, dic_last12

# ---------------- inputs ----------------
tx = pd.read_csv(os.path.join(a.indir, "transcripts.tsv"), sep="\t")
smp = pd.read_csv(os.path.join(a.indir, "samples.tsv"), sep="\t")
sample_dirs = [os.path.join(a.indir, "counts", f"{p}__{s}") for p, s in zip(smp.project, smp["sample"])]
with open(a.conserved) as f:
    next(f); scr_genes = {l.split("\t")[0].strip() for l in f}
scr_genes -= {g for g in a.scr_status_not_conserved.split(",") if g}
tx2gene = {}
with open(a.tx2gene) as f:
    for l in f:
        p = l.rstrip("\n").split("\t"); tx2gene[p[0]] = p[1]
scale_vec = None
if a.sample_scale:                       # OQ63: per-sample renormalisation (see --sample-scale)
    sc = pd.read_csv(a.sample_scale, sep="\t")
    key = {(p, s): v for p, s, v in zip(sc.project, sc["sample"], sc.scale)}
    scale_vec = numpy.array([key[(p, s)] for p, s in zip(smp.project, smp["sample"])], dtype=numpy.float64)
    print(f"sample scaling applied from {a.sample_scale}: {scale_vec.min():.4f}-{scale_vec.max():.4f}", file=sys.stderr)
print(f"{len(tx)} transcripts x {len(sample_dirs)} samples", file=sys.stderr)

cols = ['transcript_id', 'region', "mean_coverage", 'length_of_region', 'length_of_non_zero', "percentage_of_non_zero_bp",
        'index_of_first_nonzero', 'first_quartile_of_the_length', 'index_of_last_nonzero', 'last_quartile_of_the_length',
        "MAD", "idmax", "skew", "kurtosis", "flattness", "SCR_status", "gini", "gini_normalised", "stop_codon", "codon_after",
        "nucleotide_after", "codon_before", "nucleotide_before", "GC_content_CDS", "minus_one_codon", "minus_two_codon",
        "minus_three_codon", "minus_four_codon", "minus12", "minus11", "minus10", "minus9", "minus8", "minus7", "minus6",
        "minus5", "minus4", "minus3", "minus2", "minus1", "phase0_mean", "phase1_mean", "phase2_mean", "phase0_std",
        "phase1_std", "phase2_std"]
stats = []
gini_normalised = "NA"   # original carries this over between regions/transcripts; initialised to avoid NameError (not an ML feature)
key_of ={"main_orf": "main_", "second_orf": "second_", "downstream_second": "downstream_"}
for chunk, sub in tx.groupby("chunk", sort=True):
    data = [numpy.load(os.path.join(d, f"chunk_{chunk:03d}.npz")) for d in sample_dirs]
    for tid in sub.transcript_id:
        regions = {r: numpy.vstack([z[key_of[r] + tid] for z in data]) for r in key_of}
        if scale_vec is not None:
            regions = {r: m * scale_vec[:, None] for r, m in regions.items()}
        SCR_status = "YES" if tx2gene.get(tid) in scr_genes else "NO"
        arrays, excl, last4d, last12d = noise_correction_first(regions, tid, SCR_status, stats)
        for region in arrays:
            fc = numpy.delete(arrays[region], excl, axis=0)
            rm = numpy.mean(fc, axis=0)
            bp = rm
            nz = numpy.where(bp != 0)[0]
            percentage = len(nz) / len(bp)
            q1 = (len(bp) / 4) - 1
            q3 = (len(bp) / 4 * 3) - 1
            i_first, i_last = (nz[0], nz[-1]) if len(nz) else ("NA", "NA")
            sc = sorted(rm)
            if sum(sc) != 0:
                cum = numpy.cumsum([0] + sc) / sum([0] + sc)
                pos = numpy.linspace(0, 1, len(rm) + 1)
                gini = 1 - 2 * numpy.trapz(cum, x=pos)
                length = len(rm) + 1
                gini_normalised = gini / ((length + 1) / (2 * length))
            else:
                gini = "NA"   # (original then reuses gini_normalised from the previous region)
            smoothed = smoothing_average(rm, 3)
            MAD = numpy.mean(numpy.absolute(smoothed - numpy.mean(smoothed)))
            var = variation(smoothed, axis=0); idmax = numpy.argmax(var) if numpy.size(var) else "NA"
            if len(smoothed) and numpy.ptp(smoothed) == 0:   # constant profile (3-nt region): SciPy >= 1.9 returns NaN
                sk, ku = 0.0, -3.0                           # values of SciPy 1.8, used for the paper
            else:
                sk, ku = skew(smoothed), kurtosis(smoothed)
            fl = sk ** 2 + ku ** 2
            if len(rm) % 3 != 0:
                print("alert cds is wrong", tid, region, file=sys.stderr); continue
            r3 = rm.reshape((len(rm) // 3, 3))
            row = [tid, region, numpy.mean(rm), len(bp), len(nz), percentage, i_first, q1, i_last, q3, MAD, idmax, sk, ku, fl,
                   SCR_status, gini, gini_normalised] + ["NA"] * 5 + ["NA"]
            row += last4d[region] + last12d[region] + r3.mean(0).tolist() + r3.std(0).tolist()
            stats.append(row)
    print(f"chunk {chunk} done", file=sys.stderr, flush=True)

pd.DataFrame(stats, columns=cols).to_csv(a.out, sep="\t", index=False)
print(f"wrote {len(stats)} rows -> {a.out}", file=sys.stderr)
