"""
Shared P-site offset handling for the BAM-level scripts (c03a, c08, c10).

faithful  : the original offset file as used in the published analysis, INCLUDING its `default` row
            (Plastid then maps every read length; lengths 28-35 use their curated offsets).
corrected : decisions S4 + OQ54 - only the curated per-length offsets for 28-35 nt, after applying
            config/p_offset_corrections.tsv (user-approved corrections from the offset plots; a length can be
            re-assigned or excluded). Reads of any other length - including excluded ones - are discarded.

Plastid 0.5.1 VariableFivePrimeMapFactory can crash without a `default` key, so a placeholder default is
set; the per-length filter guarantees it is never applied (verified: identical counts with default 0 vs 12).
"""
import csv, os

def load_corrections(path="config/p_offset_corrections.tsv"):
    corr = {}
    if os.path.exists(path):
        for r in csv.DictReader(open(path), delimiter="\t"):
            corr.setdefault((r["project"], r["sample"]), {})[int(r["read_length"])] = r["corrected_offset"]
    return corr

def read_offsets(offsets_dir, project, sample, mode, corrections=None):
    off = {}
    for line in open(os.path.join(offsets_dir, f"{project}__{sample}_p_offsets.txt_28_35")):
        k, v = line.split()[:2]
        if k == "length":
            continue
        if k == "default":
            if mode == "faithful":
                off["default"] = int(v)
        else:
            off[int(k)] = int(v)
    if mode == "corrected":
        assert sorted(off) == list(range(28, 36)), (project, sample, off)
        for L, new in (corrections or {}).get((project, sample), {}).items():
            if new == "exclude":
                off.pop(L, None)
            else:
                off[L] = int(new)
    return off

def apply_psite_mapping(ga, off, mode):
    """Set the P-site mapping on a BAMGenomeArray; returns a short rule string for logging."""
    from plastid import VariableFivePrimeMapFactory, SizeFilterFactory   # only needed to read BAM files
    if mode == "faithful":
        ga.set_mapping(VariableFivePrimeMapFactory(off))
        return "psite_28-35+default" + str(off.get("default"))
    lengths = sorted(k for k in off if k != "default")
    filters = [SizeFilterFactory(min=L, max=L) for L in lengths]   # keep only lengths with an accepted offset
    ga.add_filter("psite_lengths", lambda read: any(f(read) for f in filters))
    m = dict(off); m["default"] = 0                                  # placeholder, never applied (see above)
    ga.set_mapping(VariableFivePrimeMapFactory(m))
    return "psite_strict_" + ",".join(map(str, lengths))
