"""Creates the density-sweep instances (benchmarks/instances/dens_*.el and MANIFEST_density.tsv).

Question (Miguel, 2026-12-04): how do the methods compare as random digraphs get denser, across the
usual models of random digraphs? Five models, about 2000 vertices, average out-degree
d in {2, 4, 8, 16, 32, 64, 256}, unweighted and with integer weights uniform in [1, 100]:

  dnm    uniform random digraph D(n, m): m = d n arcs drawn uniformly (loops and repeats dropped);
         for these sizes it is indistinguishable from D(n, p) with p = d / (n - 1)
  kout   random d-out digraph: every vertex picks d distinct out-neighbours uniformly
  reg    random d-regular digraph: union of d uniform random permutations (in- and out-degree d
         up to the few loops and repeats dropped)
  pow    directed configuration model with independent power-law in- and out-degree sequences
         (Pareto exponent 2.5), scaled to mean d, out-stubs matched to in-stubs at random
  rmat   R-MAT / Kronecker graph (Chakrabarti, Zhan, Faloutsos 2004) on 2048 vertices with the
         Graph500 parameters (0.57, 0.19, 0.19, 0.05), d n arcs drawn

Families are "density-<model>", so no other table is affected. Deterministic.

usage: python3 benchmarks/generators/make_density.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_instances as mi  # noqa: E402

SEED = 20261204
N = 2000
DEGREES = (2, 4, 8, 16, 32, 64, 256)


def dnm(n, d, rng):
    m = d * n
    return rng.integers(0, n, size=m), rng.integers(0, n, size=m)


def kout(n, d, rng):
    u, v = [], []
    for x in range(n):
        nb = rng.choice(n - 1, size=d, replace=False)
        nb[nb >= x] += 1  # skip x itself
        u.append(np.full(d, x))
        v.append(nb)
    return np.concatenate(u), np.concatenate(v)


def reg(n, d, rng):
    return np.tile(np.arange(n), d), np.concatenate([rng.permutation(n) for _ in range(d)])


def pow_(n, d, rng, alpha=2.5):
    def seq():
        x = rng.pareto(alpha - 1, size=n) + 1.0
        x *= d * n / x.sum()
        s = np.floor(x).astype(np.int64)
        s[rng.choice(n, size=d * n - int(s.sum()), replace=True, p=(x - s) / (x - s).sum())] += 1
        return s
    out_s, in_s = seq(), seq()
    return np.repeat(np.arange(n), out_s), rng.permutation(np.repeat(np.arange(n), in_s))


def rmat(n, d, rng, probs=(0.57, 0.19, 0.19, 0.05)):
    scale = int(np.ceil(np.log2(n)))
    m = d * n
    u = np.zeros(m, dtype=np.int64)
    v = np.zeros(m, dtype=np.int64)
    for _ in range(scale):
        q = rng.choice(4, size=m, p=probs)
        u = 2 * u + (q >= 2)
        v = 2 * v + (q % 2)
    perm = rng.permutation(1 << scale)  # hide the recursive structure from the vertex numbering
    return perm[u], perm[v]


MODELS = {"dnm": (dnm, "uniform random digraph D(n, m), m = d n arcs"),
          "kout": (kout, "random d-out digraph"),
          "reg": (reg, "union of d random permutations (random d-regular digraph)"),
          "pow": (pow_, "directed configuration model, power-law in/out degrees (exponent 2.5), mean d"),
          "rmat": (rmat, "R-MAT (0.57, 0.19, 0.19, 0.05), d n arcs")}


def main():
    mi.OUT.mkdir(parents=True, exist_ok=True)
    for k, (model, (fn, desc)) in enumerate(MODELS.items()):
        for j, d in enumerate(DEGREES):
            for wtd in (False, True):
                rng = np.random.default_rng([SEED, k, j, int(wtd)])
                n = 2048 if model == "rmat" else N
                u, v = fn(n, d, rng)
                mi.emit(f"dens_{model}{d}_{'w' if wtd else 'u'}", n, zip(u, v), f"density-{model}", wtd, rng,
                        note=f"{desc}, d = {d}, seed {[SEED, k, j, int(wtd)]}")
    with open(mi.OUT / "MANIFEST_density.tsv", "w") as f:
        f.write("name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16\n")
        for r in mi.rows:
            f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
