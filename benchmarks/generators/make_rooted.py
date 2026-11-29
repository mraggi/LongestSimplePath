"""Rooted variants of non-Go instances (family "rooted"): longest path starting at a fixed vertex.
Source = the smallest vertex id in the largest strongly connected component (so the source reaches at
least that component). The instance file is a symlink to the unrooted one; the manifest row carries
the source. Writes benchmarks/instances/<name>_s<src>.el (symlinks) and benchmarks/instances/MANIFEST_rooted.tsv.

usage: python3 benchmarks/generators/make_rooted.py
"""
import os
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmarks" / "instances"
BASE = ["chengyu", "oracle_movies", "gnutella04", "bitcoin_alpha", "ca_grqc", "taio_broughton", "er3_u_20000",
        "er8_w_2000", "planted4_u_20000", "rgg8_w_20000", "grid_u_158x158", "ba3_u_20000", "dagback_w_20000"]


def main():
    rows = ["name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16"]
    man = {}
    for l in (OUT / "MANIFEST.tsv").read_text().strip().split("\n")[1:]:
        r = l.split("\t")
        man[r[0]] = r
    for b in BASE:
        g = nx.DiGraph()
        with open(OUT / f"{b}.el") as f:
            n = None
            for line in f:
                if not line.strip() or line[0] in "#%":
                    continue
                p = line.split()
                if n is None:
                    n = int(p[0])
                    g.add_nodes_from(range(n))
                    continue
                if p[0] != p[1]:
                    g.add_edge(int(p[0]), int(p[1]))
        big = max(nx.strongly_connected_components(g), key=len)
        s = min(big)
        reach = len(nx.descendants(g, s)) + 1
        name = f"{b}_s{s}"
        link = OUT / f"{name}.el"
        if link.exists() or link.is_symlink():
            link.unlink()
        os.symlink(f"{b}.el", link)
        r = man[b]
        rows.append(f"{name}\trooted\t{r[2]}\t{r[3]}\t{r[4]}\t{s}\t\t{r[7]}")
        print(name, "largest SCC", len(big), "reachable from source", reach, "of", n, flush=True)
    (OUT / "MANIFEST_rooted.tsv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
