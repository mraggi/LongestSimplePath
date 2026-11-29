"""Checks the instance files in benchmarks/instances/ against the SHA-256 prefixes recorded in MANIFEST*.tsv.

usage: python3 benchmarks/generators/check_instances.py [NAME_PREFIX]
Prints one line per instance (ok / MISMATCH / missing) and a summary; exit status 1 if any file mismatches.
"""
import csv
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INST = ROOT / "benchmarks" / "instances"


def main():
    prefix = sys.argv[1] if len(sys.argv) > 1 else ""
    seen, counts = set(), {"ok": 0, "MISMATCH": 0, "missing": 0}
    for man in sorted(INST.glob("MANIFEST*.tsv")):
        for row in csv.DictReader(open(man), delimiter="\t"):
            name = row["name"]
            if name in seen or not name.startswith(prefix):
                continue
            seen.add(name)
            f = INST / f"{name}.el"
            if not f.exists():
                status = "missing"
            else:
                status = "ok" if hashlib.sha256(f.read_bytes()).hexdigest()[:16] == row["sha256_16"] else "MISMATCH"
            counts[status] += 1
            print(f"{status:8} {name}")
    print(", ".join(f"{v} {k}" for k, v in counts.items()))
    sys.exit(1 if counts["MISMATCH"] else 0)


if __name__ == "__main__":
    main()
