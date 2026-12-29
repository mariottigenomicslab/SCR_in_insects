#!/usr/bin/env python3
# =============================================================================
# C07 - Whole-genome-alignment conservation of the main ORF and the readthrough extension
#
# Biological purpose
#   For each gene, per-gene alignments of 23 Drosophila species (UCSC multiz27way, dm6) give the identity of the
#   stop codon, of the nucleotide and protein sequence, and per-position identity around the stop codon
#   (score features ix, x, xiii, xiv; Fig. 2I-J).
#
# Provenance
#   Refactor of the authors' check_msa_for_all_genes_and_get_conservation.py: the input and output folders are
#   arguments instead of fixed paths, and the 3'UTR run (Figure 2 only) is optional. --summary-gaps (y|n) sets how
#   gaps are handled in the summary metrics (sequence identity of nucleotides and protein, stop codon identity,
#   GC3): "y" = as in the original script, used for Figure 2I-J. Per-position identities always use "y".
# =============================================================================
import argparse
SUMMARY_GAPS = "y"
import os
import numpy as np
import pandas as pd
import statistics
from statistics import StatisticsError
from pyaln import Alignment
from Bio.Seq import Seq

NA = np.nan

def _safe_identity(aln, start, end, gaps="y"):
    """Return nt identity for aln columns [start:end). NA if window invalid/empty."""
    if end <= start:
        return NA
    try:
        sub = aln[:, [(start, end)]]
        return sub.score_similarity(gaps=gaps, metrics="i").iloc[0, 0]
    except Exception:
        return NA

import os
from collections import defaultdict

def _resolve_fasta_duplicates_by_mtime(folder_path, delete_older=False, verbose=True):
    """
    For each gene:
      - if both <gene>.fasta and <gene>.rev.fasta exist, keep the most recent (mtime)
      - optionally delete the older one
    Returns: list of fasta filenames to process (only chosen ones).
    """
    all_files = [f for f in os.listdir(folder_path) if f.endswith(".fasta") and not f.startswith(".")]

    # group by gene id: treat ".rev.fasta" as alternative of ".fasta"
    by_gene = defaultdict(list)
    for f in all_files:
        gene = f[:-9] if f.endswith(".rev.fasta") else f[:-6]  # strip suffix
        by_gene[gene].append(f)

    chosen = []
    for gene, files in by_gene.items():
        if len(files) == 1:
            chosen.append(files[0])
            continue

        # keep newest by modification time
        paths = [os.path.join(folder_path, f) for f in files]
        mtimes = [os.path.getmtime(p) for p in paths]
        idx_newest = max(range(len(files)), key=lambda i: mtimes[i])

        keep_file = files[idx_newest]
        chosen.append(keep_file)

        # older files
        for i, f in enumerate(files):
            if i == idx_newest:
                continue
            old_path = os.path.join(folder_path, f)
            if verbose:
                print(f"[dup] {gene}: KEEP {keep_file} | {'DELETE' if delete_older else 'SKIP'} {f}")
            if delete_older:
                try:
                    #os.remove(old_path)
                    print(old_path)
                except OSError as e:
                    print(f"[warn] could not delete {old_path}: {e}")

    return chosen



def get_alignment_species(ali):
    return [name for name, _ in ali]  # preserves current order
    
def subset_alignment_to_species(ali, species_order):
    """
    Return a new Alignment containing only species in species_order, in that order.
    Raises KeyError if any species is missing.
    """
    seqs = []
    for sp in species_order:
        seqs.append((sp, ali.get_seq(sp)))
    return Alignment(seqs)

def build_species_dict_from_second_orf(folder_path):
    """
    Returns {gene_id: [species1, species2, ...]} for SECOND_ORF alignments.
    Species order is preserved as in the fasta alignment.
    """
    fasta_files = _resolve_fasta_duplicates_by_mtime(folder_path, delete_older=False, verbose=False)
    species_by_gene = {}

    for fasta_file in fasta_files:
        gene_name = fasta_file.split(".")[0]
        ali = Alignment(open(os.path.join(folder_path, fasta_file)), fileformat="fasta")

        # Optional: if you want species list AFTER dm6-gap removal, do it here
        # dm6 = ali.get_seq("dm6")
        # dm6_keep = np.array([c != "-" for c in dm6])
        # ali = ali[:, dm6_keep]

        species_by_gene[gene_name] = get_alignment_species(ali)

    return species_by_gene
    
def add_upstream_nt_identity(row, aln, stop_start, max_nt=100):
    """
    Fill nt_id_pos_-1 .. nt_id_pos_-100.
    Values computed where positions exist; otherwise NA.
    stop_start is the 0-based index of first nt of stop codon in aln coordinates.
    """
    for offset in range(1, max_nt + 1):
        pos = stop_start - offset
        if pos < 0:
            row[f"nt_id_pos_-{offset}"] = NA
        else:
            row[f"nt_id_pos_-{offset}"] = _safe_identity(aln, pos, pos + 1)
    return row


def add_downstream_nt_identity(row, aln, max_nt=100):
    """
    Fill nt_id_pos_+1 .. nt_id_pos_+100 using the alignment start as +1.
    Values computed up to available length; otherwise NA.
    """
    L = aln.ali_length()
    for offset in range(1, max_nt + 1):
        pos = offset - 1  # +1 -> 0-based 0
        if pos >= L:
            row[f"nt_id_pos_+{offset}"] = NA
        else:
            row[f"nt_id_pos_+{offset}"] = _safe_identity(aln, pos, pos + 1)
    return row
    
    
def _safe_aa_identity(prot_aln, start, end):
    """Return AA identity for prot_aln columns [start:end). NA if invalid/empty."""
    if end <= start:
        return NA
    try:
        sub = prot_aln[:, [(start, end)]]
        return sub.score_similarity(gaps="y", metrics="i").iloc[0, 0]
    except Exception:
        return NA 
    
def _nt_aln_to_prot_aln(nt_aln):
    """
    Translate nucleotide alignment into protein alignment.
    - Uses codon-by-codon translation.
    - If codon contains any gap -> AA gap '-'.
    - Uses full codon-length (drops trailing nts if not divisible by 3).
    """
    L = nt_aln.ali_length()
    usable_len = L - (L % 3)
    if usable_len <= 0:
        return None

    aa_content = []
    for name, seq in nt_aln:
        protein = []
        for i in range(0, usable_len, 3):
            codon = seq[i:i+3]
            if len(codon) < 3:
                break
            if "-" in codon:
                protein.append("-")
            else:
                protein.append(str(Seq(codon).translate(to_stop=False)))
        aa_content.append((name, "".join(protein)))

    return Alignment(aa_content)

def add_downstream_aa_identity(row, nt_aln, max_aa=100, col_prefix="aa_id_pos_+"):
    """
    Fill aa_id_pos_+1 .. aa_id_pos_+max_aa based on AA columns starting at nt_aln position 0.
    Values computed where positions exist; otherwise NA.
    """
    prot_aln = _nt_aln_to_prot_aln(nt_aln)

    if prot_aln is None or prot_aln.ali_length() == 0:
        for offset in range(1, max_aa + 1):
            row[f"{col_prefix}{offset}"] = NA
        return row

    prot_len = prot_aln.ali_length()

    for offset in range(1, max_aa + 1):
        pos = offset - 1  # +1 -> AA index 0
        if pos >= prot_len:
            row[f"{col_prefix}{offset}"] = NA
        else:
            row[f"{col_prefix}{offset}"] = _safe_aa_identity(prot_aln, pos, pos + 1)

    return row

def add_upstream_aa_identity(row, nt_aln, stop_start, max_aa=100, col_prefix="aa_id_pos_-"):
    """
    Fill aa_id_pos_-1 .. aa_id_pos_-max_aa relative to stop codon.

    stop_start is 0-based index of first nt of stop codon in nt_aln coordinates.
    We translate the full alignment and then map stop_start to AA index:
      stop_aa_index = stop_start // 3
    Then aa_id_pos_-1 corresponds to AA column stop_aa_index - 1, etc.
    """
    prot_aln = _nt_aln_to_prot_aln(nt_aln)

    if prot_aln is None or prot_aln.ali_length() == 0:
        for offset in range(1, max_aa + 1):
            row[f"{col_prefix}{offset}"] = NA
        return row

    stop_aa_index = stop_start // 3
    prot_len = prot_aln.ali_length()

    for offset in range(1, max_aa + 1):
        aa_pos = stop_aa_index - offset
        if aa_pos < 0 or aa_pos >= prot_len:
            row[f"{col_prefix}{offset}"] = NA
        else:
            row[f"{col_prefix}{offset}"] = _safe_aa_identity(prot_aln, aa_pos, aa_pos + 1)

    return row  
    
def process_fasta_folder(folder_path, orf_type, codon_keep_threshold=0.70, min_len_nt_second_orf=3,    species_by_gene=None,           # <- dict from second_orf
    enforce_species_for_3utr=False, # <- True to enforce
    on_missing_species="NA" ):       # "NA" or "skip"):
    """
    Compute conservation metrics for each fasta alignment in folder.

    - Removes columns where dm6 has gaps.
    - Keeps codons if >= codon_keep_threshold of species have a gap-free codon (3 nts).
    - If second_orf and dm6_len < min_len_nt_second_orf -> NA metrics.
    """
    fasta_files = _resolve_fasta_duplicates_by_mtime(
        folder_path,
        delete_older=False,   # <-- set False first if you want a dry-run
        verbose=True
    )

    results = []

    for fasta_file in fasta_files:
        

        
        gene_name = fasta_file.split(".")[0]
        ali = Alignment(open(os.path.join(folder_path, fasta_file)), fileformat="fasta")

        # enforce same species set/order for 3UTR
        if enforce_species_for_3utr and orf_type == "3UTR" and species_by_gene is not None:
            wanted = species_by_gene.get(gene_name, None)
            if wanted is None:
                if on_missing_species == "skip":
                    continue
                # keep row but mark everything NA later
                wanted = None
            else:
                have = set(get_alignment_species(ali))
                missing = [sp for sp in wanted if sp not in have]
                if missing:
                    if on_missing_species == "skip":
                        continue
                    # easiest: create NA row (later) or store missing info
                    # For now, we can just set wanted=None and proceed to NA logic
                    wanted = None
                else:
                    ali = subset_alignment_to_species(ali, wanted)
            
            

        # ---- 1) Remove columns where dm6 has gaps
        dm6 = ali.get_seq("dm6")
        dm6_keep = np.array([c != "-" for c in dm6])
        ali_dm6_nogap = ali[:, dm6_keep]
        dm6_len = ali_dm6_nogap.ali_length()


        # list of species in alignment
        names = [name for name, _ in ali_dm6_nogap]
        n_seqs = len(names)

        # ---- 2) If second ORF is too short, return NA metrics
        if orf_type == "second_orf" and dm6_len < min_len_nt_second_orf:

            # ---- still compute nt identity on the dm6-gap-removed alignment
            try:
                seq_identity_nt = ali_dm6_nogap.score_similarity(gaps=SUMMARY_GAPS, metrics="i").iloc[0, 0]
            except Exception:
                seq_identity_nt = NA

            # ---- still compute stop codon identity (if dm6 ends with canonical stop)
            stop_start = dm6_len - 3
            if stop_start >= 0:
                dm6_stop = ali_dm6_nogap.get_seq("dm6")[stop_start:stop_start + 3].upper()
                if dm6_stop in {"TAA", "TAG", "TGA"}:
                    stop_codon_identity_nt = _safe_identity(ali_dm6_nogap, stop_start, stop_start + 3, gaps=SUMMARY_GAPS)
                else:
                    stop_codon_identity_nt = NA
            else:
                stop_codon_identity_nt = NA

            # ---- per-nt downstream identity: fill up to dm6_len, rest NA
            nt_dict = {}
            L = ali_dm6_nogap.ali_length()
            for i in range(1, 101):
                pos = i - 1  # +1 -> 0-based 0
                nt_dict[f"nt_id_pos_+{i}"] = _safe_identity(ali_dm6_nogap, pos, pos + 1) if pos < L else NA

            row = {
               "gene_ID": gene_name,
        "orf_type": orf_type,
        "length_of_region": dm6_len,
        "Kept_positions": 0,
        "Excluded_positions": int(len(dm6_keep) - dm6_keep.sum()),
        "seq_identity_nt": seq_identity_nt,                 # <-- keep
        "seq_identity_prot": NA,                            # <-- NA (short)
        "stop_codon_identity_nt": stop_codon_identity_nt,   # <-- keep
        "percentage_of_GC_codons": NA,
        "median_conservation_of_GC_codons": NA,
            }
            row.update(nt_dict)
            results.append(row)
            continue

        # ---- 3) Global nt identity (after dm6 gap removal)
        seq_identity_nt = ali_dm6_nogap.score_similarity(gaps=SUMMARY_GAPS, metrics="i").iloc[0, 0]

        # ---- 4) Codon retention mask using >=70% gap-free codons across species
        keep_pos = []
        GC_ending_codons = []
        all_codons = []
        GC3_conservation = []

        usable_len = dm6_len - (dm6_len % 3)

        for i in range(0, usable_len, 3):
            codon_block = ali_dm6_nogap[:, [(i, i + 3)]]

            # dm6 codon for GC metrics
            dm6_codon = None
            for name, seq in codon_block:
                if name == "dm6":
                    dm6_codon = seq.upper()


            if dm6_codon and len(dm6_codon) == 3:
                all_codons.append(dm6_codon)
                if dm6_codon[2] in ("G", "C"):
                    GC_ending_codons.append(dm6_codon)
                    gc3_col = ali_dm6_nogap[:, [(i + 2, i + 3)]]
                    GC3_conservation.append(gc3_col.score_similarity(gaps=SUMMARY_GAPS, metrics="i").iloc[0, 0])

            # count sequences with gap-free codon
            good = 0
            for name, seq in codon_block:
                if "-" not in seq:
                    good += 1

            frac_good = good / n_seqs if n_seqs else 0
            keep = frac_good >= codon_keep_threshold
            keep_pos.extend([keep, keep, keep])

        keep_pos = np.array(keep_pos, dtype=bool)

        # pad to full length (drop trailing nts if not multiple of 3)
        if keep_pos.size < dm6_len:
            pad = np.zeros(dm6_len - keep_pos.size, dtype=bool)
            keep_pos = np.concatenate([keep_pos, pad])

        ali_trim = ali_dm6_nogap[:, keep_pos]

        kept_positions = int(keep_pos.sum())
        excluded_positions = int(dm6_len - keep_pos.sum())

        # ---- 5) Protein identity (only if divisible by 3)
        if ali_trim.ali_length() > 0 and ali_trim.ali_length() % 3 == 0:
            aa_content = []
            for name, seq in ali_trim:
                protein = []

                for i in range(0, len(seq), 3):
                    codon = seq[i:i+3]

                    if len(codon) < 3:
                        continue

                    if "-" in codon:
                        protein.append("-")   # codon with gap → AA gap
                    else:
                        protein.append(str(Seq(codon).translate(to_stop=False)))

                aa_content.append((name, "".join(protein)))
            prot_aln = Alignment(aa_content)
            seq_identity_prot = prot_aln.score_similarity(gaps=SUMMARY_GAPS, metrics="i").iloc[0, 0]
        else:
            seq_identity_prot = NA

        # ---- 6) Stop codon and +/- 100 nt windows (on ali_dm6_nogap)
        stop_start = dm6_len - 3

        if stop_start >= 0:

            dm6_stop = ali_dm6_nogap.get_seq("dm6")[stop_start:stop_start + 3].upper()

            if dm6_stop in {"TAA", "TAG", "TGA"}:
                stop_codon_identity_nt = _safe_identity(
                    ali_dm6_nogap,
                    stop_start,
                    stop_start + 3,
                    gaps=SUMMARY_GAPS
                )
            else:
                # dm6 does not end in canonical stop
                stop_codon_identity_nt = NA

        else:
            stop_codon_identity_nt = NA
            
            
                # ---- 7) GC codon metrics
        percentage_of_GC_codons = (len(GC_ending_codons) / len(all_codons) * 100) if all_codons else NA
        try:
            median_conservation_of_GC_codons = statistics.median(GC3_conservation) if GC3_conservation else NA
        except StatisticsError:
            median_conservation_of_GC_codons = NA

# assemble output row
        row = {
            "gene_ID": gene_name,
            "orf_type": orf_type,
            "length_of_region": dm6_len,
            "Kept_positions": kept_positions,
            "Excluded_positions": excluded_positions,
            "seq_identity_nt": seq_identity_nt,
            "seq_identity_prot": seq_identity_prot,
            "stop_codon_identity_nt": stop_codon_identity_nt,
            "percentage_of_GC_codons": percentage_of_GC_codons,
            "median_conservation_of_GC_codons": median_conservation_of_GC_codons,
        }

        

        
        # ---- 6) Stop codon position (on ali_dm6_nogap)
        stop_start = dm6_len - 3

# ---- 7) Per-nt identity windows
# Always create all columns so output schema is stable
# Decide which set to fill based on region/orf_type

        if orf_type == "main_orf":
            row = add_upstream_nt_identity(row, ali_dm6_nogap, stop_start, max_nt=100)
            # also ensure downstream columns exist (all NA) if you want uniform schema
            for i in range(1, 101):
                row.setdefault(f"nt_id_pos_+{i}", NA)
            row = add_upstream_aa_identity(row, ali_dm6_nogap, stop_start, max_aa=33)
            for i in range(1, 34):
                row.setdefault(f"aa_id_pos_+{i}", NA)

        elif orf_type in {"second_orf", "3UTR"}:
            row = add_downstream_nt_identity(row, ali_dm6_nogap, max_nt=100)
            # also ensure upstream columns exist (all NA) if you want uniform schema
            for i in range(1, 101):
                row.setdefault(f"nt_id_pos_-{i}", NA)
            row = add_downstream_aa_identity(row, ali_dm6_nogap, max_aa=33)
            for i in range(1, 34):
                row.setdefault(f"aa_id_pos_-{i}", NA)

        else:
            #unknown region: create both sets as NA
            for i in range(1, 101):
                row[f"nt_id_pos_-{i}"] = NA
                row[f"nt_id_pos_+{i}"] = NA
            for i in range(1, 34):
                row[f"aa_id_pos_-{i}"] = NA
                row[f"aa_id_pos_+{i}"] = NA

        results.append(row)
        #print(row)

            
    return pd.DataFrame(results)


def _chunk_worker(args):
    """Run process_fasta_folder on a slice of the (already de-duplicated) file list."""
    folder, orf, files, gaps, kw = args
    global SUMMARY_GAPS, _resolve_fasta_duplicates_by_mtime
    SUMMARY_GAPS = gaps
    _resolve_fasta_duplicates_by_mtime = lambda *a, **k: files
    return process_fasta_folder(folder, orf_type=orf, **kw)

def run_region(folder, orf, workers, **kw):
    """Same rows in the same order as one process_fasta_folder call; files split into contiguous chunks."""
    if workers <= 1:
        return process_fasta_folder(folder, orf_type=orf, **kw)
    import multiprocessing as mp
    files = _resolve_fasta_duplicates_by_mtime(folder, delete_older=False, verbose=False)
    n = len(files); k = workers * 8
    chunks = [files[i * n // k:(i + 1) * n // k] for i in range(k)]
    with mp.get_context("fork").Pool(workers) as pool:
        parts = pool.map(_chunk_worker, [(folder, orf, c, SUMMARY_GAPS, kw) for c in chunks if c])
    return pd.concat(parts, ignore_index=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--main-dir"); ap.add_argument("--second-dir"); ap.add_argument("--utr3-dir", default=None)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--summary-gaps", choices=["y", "n"], default="y")
    ap.add_argument("--regions", default="main,second", help="comma list of main, second, 3UTR")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    SUMMARY_GAPS = a.summary_gaps
    regions = a.regions.split(",")
    os.makedirs(a.out_dir, exist_ok=True)
    out = lambda r: os.path.join(a.out_dir, f"info_about_positions_{r}{a.suffix}.tsv")
    if "main" in regions:
        run_region(a.main_dir, "main_orf", a.workers, codon_keep_threshold=0.7,
                   min_len_nt_second_orf=15).to_csv(out("main"), sep="\t", index=False)
    if "second" in regions:
        run_region(a.second_dir, "second_orf", a.workers, codon_keep_threshold=0.70,
                   min_len_nt_second_orf=15).to_csv(out("second"), sep="\t", index=False)
    if "3UTR" in regions:
        species_by_gene = build_species_dict_from_second_orf(a.second_dir)
        run_region(a.utr3_dir, "3UTR", a.workers, codon_keep_threshold=0.70, min_len_nt_second_orf=15,
                   species_by_gene=species_by_gene, enforce_species_for_3utr=True,
                   on_missing_species="NA").to_csv(out("3UTR"), sep="\t", index=False)
