"""Creates random graphs whose assignment optimum has many cycles (benchmarks/instances/cyc_*.el, MANIFEST_cycles.tsv).

Question (Miguel, 2026-12-05): random digraphs are easy because the optimal assignment of a random digraph looks
like a random permutation, with about ln n long cycles that patching splices cheaply (Karp 1979). Can random
graphs have many cycles instead? Short cycles are favoured by two local features, so each model turns one of
them up while keeping about 2000 vertices; unweighted, and with integer weights uniform in [1, 100]:

  sym    undirected G(n, m): d n / 2 edges drawn uniformly, both arc directions with one weight; average degree
         d in {2, 4, 8, 16, 32, 64, 256} (d n arcs, as in the density sweep). Every edge is a 2-cycle.
  recip  reciprocity r: d = 8 (16000 arcs); a fraction r of the arcs comes in opposite pairs (one weight per
         pair), the rest are single arcs; pairs and single arcs uniform. r = 0 is D(n, m) (dens_dnm8),
         r = 1 is sym with d = 8; r in {0.25, 0.5, 0.75, 0.85, 0.95} straddles Auto's symmetric threshold 0.9.
  local  locality, then rewiring: random geometric graph in the unit square with expected degree 2d = 16, each
         edge oriented one way at random (about d = 8 out-arcs per vertex, no 2-cycles); then the head of each
         arc is moved to a uniform random vertex with probability beta in {0, 0.01, 0.03, 0.1, 0.3, 1}
         (Watts-Strogatz-like). beta = 1 is close to a random 8-out digraph.

Families are "cycles-sym", "cycles-recip", "cycles-local", so no other table is affected. Deterministic.

--tune (2026-12-07): the same models with another seed (TUNE_SEED), prefix cyct_, family "cycles-tune", weighted
d in {8, 32}, r in {0.5, 0.85}, beta in {0.03, 0.3}, plus unweighted d = 4 and r = 0.75. These graphs are used only to
choose the constants of the rotation-extension local search (re_temp, re_max), never in a reported table.
2026-12-08: weighted d = 16 and 64 added (each graph has its own seed, so the other eight are unchanged), to tune the
weight search on dense undirected graphs, where LKH-3 beat auto in the 8-thread benchmark.

usage: python3 benchmarks/generators/make_cycles.py [--tune]
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_instances as mi  # noqa: E402

SEED = 20261205
TUNE_SEED = 20261207
N = 2000
SYM_DEGREES = (2, 4, 8, 16, 32, 64, 256)
RECIP = (0.25, 0.5, 0.75, 0.85, 0.95)
BETAS = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0)
D = 8


def tag(x):
    """0.85 -> '085', 1.0 -> '100', 0.01 -> '001'"""
    return "%03d" % round(100 * x)


def unordered_pairs(n, k, rng, taken=None):
    """k distinct unordered pairs {u, v}, u != v, uniform, avoiding `taken` (set of (min, max))"""
    taken = set() if taken is None else taken
    out = []
    while len(out) < k:
        u = rng.integers(0, n, size=2 * (k - len(out)))
        v = rng.integers(0, n, size=2 * (k - len(out)))
        for a, b in zip(u.tolist(), v.tolist()):
            if a == b:
                continue
            p = (min(a, b), max(a, b))
            if p in taken:
                continue
            taken.add(p)
            out.append((a, b))
            if len(out) == k:
                break
    return out


def emit_pairs(name, n, singles, doubles, family, weighted, rng, note):
    """singles: arcs (u, v); doubles: pairs {u, v} written in both directions with one weight"""
    if weighted:
        ws = rng.integers(1, 101, size=len(singles))
        wd = rng.integers(1, 101, size=len(doubles))
        arcs = [(u, v, int(w)) for (u, v), w in zip(singles, ws)]
        arcs += [a for (u, v), w in zip(doubles, wd) for a in ((u, v, int(w)), (v, u, int(w)))]
    else:
        arcs = list(singles) + [a for (u, v) in doubles for a in ((u, v), (v, u))]
    mi.write(name, n, arcs, family, weighted, note=note)


def sym(d, wtd, rng):
    doubles = unordered_pairs(N, d * N // 2, rng)
    return [], doubles


def recip(r, wtd, rng):
    m = D * N
    k = round(r * m / 2)  # opposite pairs, 2k arcs
    taken = set()
    doubles = unordered_pairs(N, k, rng, taken)
    singles = unordered_pairs(N, m - 2 * k, rng, taken)  # pairs not used by the doubles, one random direction
    return singles, doubles


def local(beta, wtd, rng):
    from scipy.spatial import cKDTree
    pts = rng.random((N, 2))
    r = math.sqrt(2 * D / (math.pi * N))
    pairs = cKDTree(pts).query_pairs(r, output_type="ndarray")
    flip = rng.random(len(pairs)) < 0.5
    u = np.where(flip, pairs[:, 1], pairs[:, 0])
    v = np.where(flip, pairs[:, 0], pairs[:, 1])
    move = rng.random(len(u)) < beta
    new = rng.integers(0, N - 1, size=len(u))
    new = new + (new >= u)  # uniform over the other vertices
    v = np.where(move, new, v)
    arcs = sorted({(int(a), int(b)) for a, b in zip(u, v) if a != b})
    return arcs, []


def main():
    tune = "--tune" in sys.argv[1:]
    mi.OUT.mkdir(parents=True, exist_ok=True)
    jobs = [("sym", d, f"cyc_sym{d}", f"undirected G(n, m), {d * N // 2} edges (average degree {d}), both directions")
            for d in SYM_DEGREES]
    jobs += [("recip", r, f"cyc_recip{tag(r)}", f"random digraph with {D * N} arcs, reciprocity {r} (a fraction {r} of "
              f"the arcs in opposite pairs with one weight)") for r in RECIP]
    jobs += [("local", b, f"cyc_local{tag(b)}", f"random geometric graph (expected degree {2 * D}), edges oriented at random, "
              f"heads rewired to uniform vertices with probability {b}") for b in BETAS]
    fn = {"sym": sym, "recip": recip, "local": local}
    tune_set = {("sym", 8, True), ("sym", 16, True), ("sym", 32, True), ("sym", 64, True), ("recip", 0.5, True), ("recip", 0.85, True),
                ("local", 0.03, True), ("local", 0.3, True), ("sym", 4, False), ("recip", 0.75, False)}
    for k, (model, x, base, desc) in enumerate(jobs):
        for wtd in (False, True):
            if tune and (model, x, wtd) not in tune_set:
                continue
            seed = [TUNE_SEED if tune else SEED, k, int(wtd)]
            rng = np.random.default_rng(seed)
            singles, doubles = fn[model](x, wtd, rng)
            name = f"{base}_{'w' if wtd else 'u'}"
            emit_pairs(name.replace("cyc_", "cyct_") if tune else name, N, singles, doubles,
                       "cycles-tune" if tune else f"cycles-{model}", wtd, rng, note=f"{desc}; seed {seed}")
    with open(mi.OUT / ("MANIFEST_cycles_tune.tsv" if tune else "MANIFEST_cycles.tsv"), "w") as f:
        f.write("name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16\n")
        for r in mi.rows:
            f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
