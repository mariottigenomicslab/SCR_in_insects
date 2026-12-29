#!/usr/bin/env python3
"""Is a step of the pipeline finished? Standard library only; reads files, never deletes any.

  check_outputs.py --resolve <folder>          absolute path of the results folder; stops if the folder is unsafe
  check_outputs.py <results> <step>            exit 0 = finished, 3 = not started, 1 = started but not complete
  check_outputs.py <results> <step> --mark     after a run: check the files, then write the marker logs/<step>.finished

A step is finished when its marker exists AND every file listed for it in config/expected_outputs.tsv is present, not empty
and not cut short (PDF, PNG and gzip files are checked to their end), AND its SUMMARY.tsv (if any) has no FAILED line.
"""
import gzip, os, sys

ROOT = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def resolve(folder):
    p = os.path.realpath(folder)
    if p == ROOT or ROOT.startswith(p.rstrip(os.sep) + os.sep):
        sys.exit(f"STOP: SCR_RESULTS={folder} is the pipeline folder itself or a folder above it; give a separate folder")
    if p.startswith(ROOT + os.sep):
        top = os.path.relpath(p, ROOT).split(os.sep)[0]
        if top in ("config", "docs") or top[:2] in ("1_", "2_", "3_", "4_", "5_", "6_", "7_", "8_"):
            sys.exit(f"STOP: SCR_RESULTS={folder} is inside the pipeline's own folder {top}/; give a separate folder")
    if any(c.isspace() for c in p):
        sys.exit(f"STOP: the results folder must not contain spaces: {p}")
    return p


def problem(path):
    if not os.path.isfile(path):
        return "missing"
    size = os.path.getsize(path)
    if size == 0:
        return "empty"
    with open(path, "rb") as f:
        head = f.read(8); f.seek(max(0, size - 1024)); tail = f.read()
    if path.endswith(".pdf") and not (head.startswith(b"%PDF") and b"%%EOF" in tail):
        return "incomplete PDF"
    if path.endswith(".png") and not (head == b"\x89PNG\r\n\x1a\n" and b"IEND" in tail):
        return "incomplete PNG"
    if path.endswith(".gz"):
        try:
            with gzip.open(path) as f:
                while f.read(1 << 20):
                    pass
        except (OSError, EOFError):
            return "incomplete gzip file"
    return None


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--resolve":
        print(resolve(sys.argv[2])); return 0
    if len(sys.argv) not in (3, 4) or (len(sys.argv) == 4 and sys.argv[3] != "--mark"):
        sys.exit(__doc__)
    res, step, mark = sys.argv[1], sys.argv[2], len(sys.argv) == 4
    with open(os.path.join(ROOT, "config", "expected_outputs.tsv"), encoding="utf-8") as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip() and not l.startswith("#")][1:]
    files = [r[1] for r in rows if r[0] == step]
    if not files:
        sys.exit(f"STOP: unknown step '{step}' (config/expected_outputs.tsv)")
    folder = os.path.commonpath([os.path.dirname(f) for f in files])
    marker = os.path.join(res, "logs", step + ".finished")
    if not mark and not os.path.exists(marker) and not os.path.isdir(os.path.join(res, folder)):
        return 3
    bad = [f"{f}: {p}" for f in files for p in [problem(os.path.join(res, f))] if p]
    s = os.path.join(res, folder, "SUMMARY.tsv")
    if os.path.isfile(s):
        with open(s, encoding="utf-8") as f:
            bad += [f"{folder}/SUMMARY.tsv: {l.split(chr(9))[0]} did not finish" for l in f if "\tFAILED" in l or "\tSKIPPED" in l]
    if not bad and mark:
        os.makedirs(os.path.dirname(marker), exist_ok=True)
        with open(marker, "w", encoding="utf-8") as f:
            f.write(f"{len(files)} expected files checked\n")
    if not bad and (mark or os.path.exists(marker)):
        return 0
    print(f"STOP: step {step} is not complete in {res}/{folder}", file=sys.stderr)
    for b in bad[:8]:
        print(f"  {b}", file=sys.stderr)
    if len(bad) > 8:
        print(f"  ... and {len(bad) - 8} more", file=sys.stderr)
    if not bad:
        print("  all expected files are there, but the run did not reach its end (no marker), so a table may be cut short", file=sys.stderr)
    if not mark:
        print(f"  Nothing was deleted. Rename or remove {res}/{folder}, then run again.", file=sys.stderr)
    return 1


sys.exit(main())
