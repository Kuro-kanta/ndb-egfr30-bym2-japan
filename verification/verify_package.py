#!/usr/bin/env python3
"""Verify the integrity of this package.

Usage (from anywhere):  python verification/verify_package.py [<package root>]

1. Every file listed in MANIFEST_SHA256.csv must exist and have the recorded SHA-256; files that are not listed are reported (the folder .git, the folders runs/, checks/ and outputs/ of the kits and __pycache__ are ignored).
2. The analysis dataset must match the SHA-256 recorded in data/final_input/CSV一覧.csv.
3. The reference main-analysis run must be marked COMPLETED.
Only the Python standard library is used. Exit code 0 = everything passed.
"""
import csv
import hashlib
import sys
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv):
    root = Path(argv[1]).resolve() if len(argv) > 1 else Path(__file__).resolve().parent.parent
    problems = []
    manifest = root / "MANIFEST_SHA256.csv"
    if not manifest.exists():
        print("MANIFEST_SHA256.csv not found in", root)
        return 1
    n = 0
    with open(manifest, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            p = root / row["path"]
            n += 1
            if not p.exists():
                problems.append("missing: " + row["path"])
            elif sha256(p) != row["sha256"].lower():
                problems.append("SHA-256 differs: " + row["path"])
    print("manifest: %d files checked" % n)
    listed = set()
    with open(manifest, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            listed.add(row["path"])
    for q in sorted(root.rglob("*")):
        rel = q.relative_to(root).as_posix()
        parts = rel.split("/")
        if q.is_file() and rel != "MANIFEST_SHA256.csv" and rel not in listed and "__pycache__" not in parts \
                and parts[0] != ".git" \
                and not (len(parts) > 2 and parts[0] == "code" and parts[2] in ("runs", "checks", "outputs")):
            problems.append("not in manifest: " + rel)
    index = root / "data" / "final_input" / "CSV一覧.csv"
    if not index.exists():
        problems.append("missing: data/final_input/CSV一覧.csv")
    else:
        with open(index, encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                p = root / "data" / "final_input" / row["relative_path"]
                ok = p.exists() and sha256(p) == row["sha256"].lower()
                print(("PASS  " if ok else "FAIL  ") + "analysis dataset " + row["relative_path"])
                if not ok:
                    problems.append("analysis dataset SHA-256 mismatch")
    st = root / "reference_outputs" / "main_analysis_run" / "STATUS.txt"
    ok = st.exists() and st.read_text(encoding="utf-8-sig").startswith("COMPLETED")
    print(("PASS  " if ok else "FAIL  ") + "reference run STATUS")
    if not ok:
        problems.append("reference run is not COMPLETED")
    for p in problems:
        print("PROBLEM:", p)
    print("OK" if not problems else "%d problem(s)" % len(problems))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
