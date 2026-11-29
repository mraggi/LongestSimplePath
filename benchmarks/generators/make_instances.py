"""Creates every benchmark instance in benchmarks/instances/ (0-based edge lists "n m" + "u v [w]")
and benchmarks/instances/MANIFEST.tsv (name, family, n, m, weighted, rooted source, known optimum /
bounds, sha256). Deterministic: re-running produces byte-identical files.

usage: python3 make_instances.py [--only PREFIX] [--skip-large]
"""
import hashlib, math, re, shutil, subprocess, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmarks" / "instances"
NET = ROOT / "benchmarks" / "external" / "literature"
TAIO = ROOT / "benchmarks" / "external" / "literature" / "TAIO"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from gogame import game_graph  # noqa: E402

rows = []


def write(name, n, arcs, family, weighted, source="", known="", note=""):
    path = OUT / f"{name}.el"
    arcs = sorted(set(arcs))
    with open(path, "w") as f:
        f.write(f"# {name}: {family}. {note}\n")
        f.write(f"{n} {len(arcs)}\n")
        for a in arcs:
            f.write(" ".join(str(x) for x in a) + "\n")
    h = hashlib.sha256(path.read_bytes()).hexdigest()[:16]
    rows.append((name, family, n, len(arcs), "yes" if weighted else "no", source, known, h))
    print(name, n, len(arcs), flush=True)


def read_el(path):
    lines = [l for l in open(path) if l.strip() and not l.startswith("#")]
    n, m = map(int, lines[0].split())
    arcs = []
    for l in lines[1:]:
        p = list(map(int, l.split()))
        arcs.append(tuple(p) if len(p) == 3 else (p[0], p[1]))
    return n, arcs


# ------------------------------------------------------------------ literature instances

LIT = ROOT / "benchmarks" / "external" / "literature"  # downloaded SNAP files; chengyu.txt and TAIO/ if obtained from their providers
ORACLE_TITLES = ROOT / "benchmarks" / "data" / "oracle_mdc2015_titles.txt"
SNAP_URL = "https://snap.stanford.edu/data/"
SNAP = [  # (name, SNAP file, weighted, note); vertices renumbered in order of first appearance in the file
    ("ca_grqc", "ca-GrQc.txt.gz", False, "SNAP ca-GrQc (both arc directions)"),
    ("gnutella04", "p2p-Gnutella04.txt.gz", False, "SNAP p2p-Gnutella04"),
    ("gnutella06", "p2p-Gnutella06.txt.gz", False, "SNAP p2p-Gnutella06"),
    ("bitcoin_alpha", "soc-sign-bitcoinalpha.csv.gz", True, "SNAP soc-sign-bitcoin-alpha, weight = |rating| (1..10)"),
    ("bitcoin_otc", "soc-sign-bitcoinotc.csv.gz", True, "SNAP soc-sign-bitcoin-otc, weight = |rating| (1..10)"),
]


def snap_graph(fn, weighted):
    """SNAP edge list (or the bitcoin csv: source,target,rating,time) -> (n, arcs), vertices numbered in order of
    first appearance; on the bitcoin trust networks the weight is the absolute value of the rating."""
    import gzip, urllib.request
    path = LIT / fn
    if not path.exists():
        LIT.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(SNAP_URL + fn, path)
    ids, arcs = {}, []
    for line in gzip.open(path, "rt"):
        if not line.strip() or line.startswith("#"):
            continue
        p = line.strip().split("," if fn.endswith(".csv.gz") else None)
        u, v = (ids.setdefault(int(x), len(ids)) for x in p[:2])
        arcs.append((u, v, abs(int(p[2]))) if weighted else (u, v))
    return len(ids), arcs


def movie_graph(path):
    """The Oracle MDC 2015 digraph: titles sorted bytewise; an arc a -> b whenever a suffix of a starting after a
    space is a proper prefix of b (b != a; the shortest such overlap counts), weighted by the number of characters
    the chained title adds, len(a) + len(b) - 2 * overlap (the construction of the 2015 contest entry)."""
    import bisect
    raw = path.read_bytes().split(b"\n")
    if raw and raw[-1] == b"":
        raw.pop()
    T = sorted(raw)
    arcs = []
    for i, t in enumerate(T):
        added = set()
        for l in range(len(t) - 1, 0, -1):
            if t[l:l + 1] != b" ":
                continue
            suf = t[l + 1:]
            k = bisect.bisect_left(T, suf)
            while k < len(T) and T[k].startswith(suf):
                if len(suf) < len(T[k]) and k != i and k not in added:
                    arcs.append((i, k, len(t) + len(T[k]) - 2 * len(suf)))
                    added.add(k)
                k += 1
    return len(T), arcs


def networks():
    chengyu = next((f for f in (NET / "chengyu.txt", LIT / "chengyu.txt") if f.exists()), None)
    if chengyu:
        n, arcs = read_el(chengyu)
        write("chengyu", n, arcs, "literature", False, note="Chinese idiom chain digraph (P. Esperet, 2018)")
    else:
        print("skipping chengyu: not publicly available (see the benchmark README)")
    for name, fn, w, note in SNAP:
        n, arcs = snap_graph(fn, w)
        write(name, n, arcs, "literature", w, note=note)
    n, arcs = movie_graph(ORACLE_TITLES)
    write("oracle_movies", n, arcs, "literature", True, note="Oracle MDC 2015 movie titles, built by code_2018 MovieGraph")


def taio():
    global TAIO
    if not TAIO.exists() and (LIT / "TAIO").exists():
        TAIO = LIT / "TAIO"
    if not TAIO.exists():
        print(f"skipping the TAIO instances: {TAIO} not found (third-party files, see the benchmark README)")
        return
    # Portugal et al. (2010) instances: UNDIRECTED weighted graphs (matgraph 'graph'); costs in custo(i,j)
    for name, grf, cost in [("taio_broughton", "broughton/broughton.grf", "broughton/broughton_custo.txt"),
                            ("taio_cumberland", "cumberland/cumberland.grf", "cumberland/cumberland_custo.txt")]:
        g = (TAIO / grf).read_text(errors="replace")
        n = int(re.search(r"nverts\s*=\s*(\d+)", g).group(1))
        a, b = [], []
        for var, lst in (("a", a), ("b", b)):
            for m in re.finditer(r"\b%s\(\d+:\d+\)\s*=\s*\[([^\]]*)\]" % var, g):
                lst.append([int(x) for x in m.group(1).replace(";", " ").split()])
        # chunks overlap by one element (a(1:21), a(21:41), ...): merge
        def merge(chunks):
            out = list(chunks[0])
            for c in chunks[1:]:
                out += c[1:]
            return out
        A, B = merge(a), merge(b)
        c = {}
        for m in re.finditer(r"custo\((\d+),(\d+)\)\s*=\s*(\d+)", (TAIO / cost).read_text(errors="replace")):
            i, j, w = int(m.group(1)), int(m.group(2)), int(m.group(3))
            c[(min(i, j), max(i, j))] = w
        arcs = []
        missing = 0
        for i, j in zip(A, B):
            key = (min(i, j), max(i, j))
            if key not in c:
                missing += 1
                continue
            w = c[key]
            arcs.append((i - 1, j - 1, w))
            arcs.append((j - 1, i - 1, w))
        note = f"Portugal et al. 2010 instance, undirected ({len(A)} edges listed, {missing} without cost skipped)"
        write(name, n, arcs, "literature", True, note=note)


GO = {  # id: known value (README table): exact or [lower, upper]
    2097151: "882", 268435455: "2032", 33150580: "1560", 6466304: "3256", 2168480: "2400",
    272804608: "6648", 68719476735: "4590", 816133056: "[4692,4810]", 816140800: "[9230,9264]",
    820437760: "[6333,6562]", 830985889: "[3253,3638]", 1932875168: "[3215,3378]",
    1932908036: "[3796,3920]", 4076070560: "[3343,3402]", 4135458444: "[3140,3276]",
}


def go():
    for gid, known in GO.items():
        n, arcs = game_graph(gid)
        write(f"go_{gid}", n, arcs, "go", False, source="0", known=known,
              note="GoGameGraphs id %d, longest path from vertex 0 (empty position)" % gid)


# ------------------------------------------------------------------ random families

def weights(rng, k, weighted):
    return rng.integers(1, 101, size=k) if weighted else None


def emit(name, n, pairs, family, weighted, rng, known="", note=""):
    pairs = [(int(u), int(v)) for u, v in pairs if u != v]
    pairs = sorted(set(pairs))
    if weighted:
        w = weights(rng, len(pairs), True)
        arcs = [(u, v, int(x)) for (u, v), x in zip(pairs, w)]
    else:
        arcs = pairs
    write(name, n, arcs, family, weighted, known=known, note=note)


def er(n, d, weighted, seed):
    rng = np.random.default_rng(seed)
    m = int(d * n)
    u = rng.integers(0, n, size=m)
    v = rng.integers(0, n, size=m)
    emit(f"er{d}_{'w' if weighted else 'u'}_{n}", n, zip(u, v), "erdos-renyi", weighted, rng,
         note=f"G(n, m) digraph, m = {d}n arcs drawn uniformly (duplicates/loops dropped), seed {seed}")


def planted(n, d, weighted, seed):
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    path = list(zip(perm[:-1], perm[1:]))
    extra = int((d - 1) * n)
    u = rng.integers(0, n, size=extra)
    v = rng.integers(0, n, size=extra)
    known = str(n - 1) if not weighted else ""
    emit(f"planted{d}_{'w' if weighted else 'u'}_{n}", n, list(path) + list(zip(u, v)), "planted-hamiltonian", weighted, rng,
         known=known, note=f"Hamiltonian path on a random permutation plus {d - 1}n random arcs (v3 construction), seed {seed}")


def rgg(n, deg, weighted, seed):
    from scipy.spatial import cKDTree
    rng = np.random.default_rng(seed)
    pts = rng.random((n, 2))
    r = math.sqrt(deg / (math.pi * n))
    pairs = cKDTree(pts).query_pairs(r, output_type="ndarray")
    arcs = []
    for i, j in pairs:
        if weighted:
            w = 1 + int(round(99 * np.linalg.norm(pts[i] - pts[j]) / r))
            arcs += [(int(i), int(j), w), (int(j), int(i), w)]
        else:
            arcs += [(int(i), int(j)), (int(j), int(i))]
    write(f"rgg{deg}_{'w' if weighted else 'u'}_{n}", n, arcs, "random-geometric", weighted,
          note=f"random geometric graph in the unit square, expected degree {deg}, both arc directions, weights ~ distance; seed {seed}")


def grid(L, obstacles, weighted, seed):
    rng = np.random.default_rng(seed)
    free = rng.random((L, L)) >= obstacles
    idx = -np.ones((L, L), dtype=np.int64)
    idx[free] = np.arange(int(free.sum()))
    n = int(free.sum())
    pairs = []
    for x in range(L):
        for y in range(L):
            if not free[x, y]:
                continue
            for dx, dy in ((1, 0), (0, 1)):
                X, Y = x + dx, y + dy
                if X < L and Y < L and free[X, Y]:
                    pairs.append((idx[x, y], idx[X, Y]))
    arcs = []
    w = weights(rng, len(pairs), weighted)
    for k, (i, j) in enumerate(pairs):
        if weighted:
            arcs += [(int(i), int(j), int(w[k])), (int(j), int(i), int(w[k]))]
        else:
            arcs += [(int(i), int(j)), (int(j), int(i))]
    write(f"grid_{'w' if weighted else 'u'}_{L}x{L}", n, arcs, "grid-maze", weighted,
          note=f"{L}x{L} grid, {int(obstacles * 100)}% random obstacles, 4-neighbourhood, both directions; seed {seed}")


def scalefree(n, mdeg, weighted, seed):
    import networkx as nx
    rng = np.random.default_rng(seed)
    g = nx.barabasi_albert_graph(n, mdeg, seed=seed)
    pairs = []
    for u, v in g.edges():
        if rng.random() < 0.5:
            u, v = v, u
        pairs.append((u, v))
        if rng.random() < 0.1:
            pairs.append((v, u))
    emit(f"ba{mdeg}_{'w' if weighted else 'u'}_{n}", n, pairs, "scale-free", weighted, rng,
         note=f"Barabasi-Albert graph (m={mdeg}) with random orientations, 10% of edges in both directions; seed {seed}")


def dagback(n, d, back, weighted, seed):
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    m = int(d * n)
    u = rng.integers(0, n, size=m)
    v = rng.integers(0, n, size=m)
    lo, hi = np.minimum(u, v), np.maximum(u, v)
    # forward arcs along perm, with endpoints at bounded rank distance to keep paths long
    span = rng.integers(1, 50, size=m)
    a = rng.integers(0, n, size=m)
    b = np.minimum(a + span, n - 1)
    pairs = [(perm[x], perm[y]) for x, y in zip(a, b) if x != y]
    k = int(back * m)
    a = rng.integers(0, n, size=k)
    b = np.maximum(a - rng.integers(1, 200, size=k), 0)
    pairs += [(perm[x], perm[y]) for x, y in zip(a, b) if x != y]
    emit(f"dagback_{'w' if weighted else 'u'}_{n}", n, pairs, "dag-plus-back-arcs", weighted, rng,
         note=f"local random DAG ({d}n forward arcs of rank span < 50) plus {back:.0%} short back arcs; seed {seed}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else ""
    skip_large = "--skip-large" in sys.argv
    jobs = [("lit", networks), ("taio", taio), ("go", go)]
    seed = 20261125
    for N in (2000, 20000):
        for wtd in (False, True):
            t = "w" if wtd else "u"
            jobs += [
                (f"er3_{t}_{N}", lambda N=N, wtd=wtd: er(N, 3, wtd, seed + 1)),
                (f"er8_{t}_{N}", lambda N=N, wtd=wtd: er(N, 8, wtd, seed + 2)),
                (f"planted4_{t}_{N}", lambda N=N, wtd=wtd: planted(N, 4, wtd, seed + 3)),
                (f"rgg8_{t}_{N}", lambda N=N, wtd=wtd: rgg(N, 8, wtd, seed + 4)),
                (f"grid_{t}_{N}", lambda N=N, wtd=wtd: grid(int(round(math.sqrt(N / 0.8))), 0.2, wtd, seed + 5)),
                (f"ba3_{t}_{N}", lambda N=N, wtd=wtd: scalefree(N, 3, wtd, seed + 6)),
                (f"dagback_{t}_{N}", lambda N=N, wtd=wtd: dagback(N, 3, 0.02, wtd, seed + 7)),
            ]
    # the family and size of the claim in the 2016 preprint (n = 10^4, m = 10^5)
    jobs.append(("planted10_u_10000", lambda: planted(10000, 10, False, seed + 8)))
    if not skip_large:
        N = 200000
        jobs += [("er3_u_200000", lambda: er(N, 3, False, seed + 1)),
                 ("planted4_u_200000", lambda: planted(N, 4, False, seed + 3)),
                 ("grid_u_200000", lambda: grid(int(round(math.sqrt(N / 0.8))), 0.2, False, seed + 5))]
    for name, fn in jobs:
        if only and not name.startswith(only):
            continue
        fn()
    man = OUT / ("MANIFEST.tsv" if not only else f"MANIFEST_{only}.tsv")
    with open(man, "w") as f:
        f.write("name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
