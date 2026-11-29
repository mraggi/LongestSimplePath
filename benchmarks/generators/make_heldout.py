"""Creates the held-out instances (benchmarks/instances/*_h.el and MANIFEST_heldout.tsv).

The preset `auto` and the CP-SAT polish rule of hybrid.py were designed on 2026-11-28 after the results
on the main benchmark were known. To test them out of sample, this script draws new graphs from the
same seven synthetic generators and sizes as the main benchmark (make_instances.py), with a different
seed that was never used before. Names get the suffix `_h` and families the prefix `heldout-`, so the
main tables are unaffected. Deterministic: re-running produces byte-identical files.

usage: python3 benchmarks/generators/make_heldout.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_instances as mi  # noqa: E402

SEED = 20261129  # the main benchmark uses 20261125 + k

_write = mi.write


def write_heldout(name, n, arcs, family, weighted, source="", known="", note=""):
    _write(f"{name}_h", n, arcs, f"heldout-{family}", weighted, source, known, note + " (held-out draw)")


mi.write = write_heldout


def main():
    mi.OUT.mkdir(parents=True, exist_ok=True)
    for N in (2000, 20000):
        for wtd in (False, True):
            mi.er(N, 3, wtd, SEED + 1)
            mi.er(N, 8, wtd, SEED + 2)
            mi.planted(N, 4, wtd, SEED + 3)
            mi.rgg(N, 8, wtd, SEED + 4)
            mi.grid(int(round(math.sqrt(N / 0.8))), 0.2, wtd, SEED + 5)
            mi.scalefree(N, 3, wtd, SEED + 6)
            mi.dagback(N, 3, 0.02, wtd, SEED + 7)
    with open(mi.OUT / "MANIFEST_heldout.tsv", "w") as f:
        f.write("name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16\n")
        for r in mi.rows:
            f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
