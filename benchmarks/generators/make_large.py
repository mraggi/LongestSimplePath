"""Build large-scale benchmark instances (n ~ 6e4 .. 2.56e6, m up to 2.71e7) in benchmarks/instances/
and record them in benchmarks/instances/MANIFEST_large.tsv (with family = large-* so analyze.py's main
tables remain completely isolated).

Sources:
  1. SNAP directed, road, and signed social/communication/web networks (data/external/large_raw/*.txt.gz)
  2. 13-node and 14-node Go game graphs (beyond Farneback's 12-node GoGameGraphs limit), via gogame_fast.cpp
  3. Half-million to million-vertex weighted/unweighted synthetic graphs (RGG, grid-maze, Erdos-Renyi, planted)
"""
import gzip, hashlib, math, subprocess
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "benchmarks" / "external" / "large_raw"
OUT = ROOT / "benchmarks" / "instances"
FAST_CPP = ROOT / "benchmarks" / "generators" / "gogame_fast.cpp"
FAST_BIN = ROOT / "build" / "gogame_fast"

rows = []


def sha16(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()[:16]


def record(name, family, n, m, weighted, source="", known=""):
    path = OUT / f"{name}.el"
    h = sha16(path)
    rows.append((name, family, n, m, "yes" if weighted else "no", source, known, h))
    print(f"{name:22s}  family={family:11s}  n={n:9,d}  m={m:10,d}  w={'yes' if weighted else 'no ':3s}  sha={h}", flush=True)


def write_arrays(name, family, n, u, v, w, weighted, source="", known="", note=""):
    """Deduplicate (u, v) keeping max weight (and dropping u == v) using NumPy, then stream to .el."""
    u = np.asarray(u, dtype=np.int64)
    v = np.asarray(v, dtype=np.int64)
    mask = u != v
    u, v = u[mask], v[mask]
    if weighted:
        w = np.asarray(w, dtype=np.int64)[mask]
        order = np.lexsort((-w, v, u))
        u, v, w = u[order], v[order], w[order]
        keep = np.empty(len(u), dtype=bool)
        if len(u) > 0:
            keep[0] = True
            keep[1:] = (u[1:] != u[:-1]) | (v[1:] != v[:-1])
        u, v, w = u[keep], v[keep], w[keep]
    else:
        order = np.lexsort((v, u))
        u, v = u[order], v[order]
        keep = np.empty(len(u), dtype=bool)
        if len(u) > 0:
            keep[0] = True
            keep[1:] = (u[1:] != u[:-1]) | (v[1:] != v[:-1])
        u, v = u[keep], v[keep]

    m = int(len(u))
    path = OUT / f"{name}.el"
    with open(path, "w", buffering=1 << 20) as f:
        f.write(f"# {name}: {family}. {note}\n")
        f.write(f"{n} {m}\n")
        CHUNK = 200_000
        if weighted:
            for i in range(0, m, CHUNK):
                sl = slice(i, min(i + CHUNK, m))
                lines = [f"{a} {b} {c}\n" for a, b, c in zip(u[sl].tolist(), v[sl].tolist(), w[sl].tolist())]
                f.writelines(lines)
        else:
            for i in range(0, m, CHUNK):
                sl = slice(i, min(i + CHUNK, m))
                lines = [f"{a} {b}\n" for a, b in zip(u[sl].tolist(), v[sl].tolist())]
                f.writelines(lines)
    record(name, family, n, m, weighted, source=source, known=known)


def build_snap(name, gz_name, family, weighted, note):
    src = RAW / gz_name
    if not src.exists():
        raise FileNotFoundError(f"{src} missing")
    us, vs, ws = [], [], []
    with gzip.open(src, "rt", errors="replace") as f:
        for line in f:
            s = line.lstrip()
            if not s or s[0] in "#%":
                continue
            p = s.split()
            us.append(int(p[0]))
            vs.append(int(p[1]))
            if weighted:
                ws.append(int(p[2]))
    u_raw = np.array(us, dtype=np.int64)
    v_raw = np.array(vs, dtype=np.int64)
    verts = np.unique(np.concatenate([u_raw, v_raw]))
    n = int(len(verts))
    u = np.searchsorted(verts, u_raw)
    v = np.searchsorted(verts, v_raw)
    w = np.array(ws, dtype=np.int64) if weighted else None
    write_arrays(name, family, n, u, v, w, weighted, note=note)


def build_go_large():
    FAST_BIN.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["g++", "-O3", "-std=c++20", str(FAST_CPP), "-o", str(FAST_BIN)], check=True)
    boards = [
        ("go_13_3x4p1", "115312436454664325221"),
        ("go_14_2x7", "1257436366798170280336310821"),
    ]
    for name, gid in boards:
        path = OUT / f"{name}.el"
        out = subprocess.run([str(FAST_BIN), gid, str(path)], capture_output=True, text=True, check=True).stdout.strip()
        kv = dict(tok.split("=") for tok in out.split() if "=" in tok)
        n, m = int(kv["n"]), int(kv["m"])
        record(name, "large-go", n, m, False, source="0", known="")


def build_synthetics():
    from scipy.spatial import cKDTree
    seed = 20261128

    # 1. Weighted Random Geometric Graph n = 500,000, expected degree 8 (m ~ 4,000,000)
    n_rgg, deg = 500_000, 8
    rng = np.random.default_rng(seed)
    pts = rng.random((n_rgg, 2))
    r = math.sqrt(deg / (math.pi * n_rgg))
    pairs = cKDTree(pts).query_pairs(r, output_type="ndarray")
    i_idx, j_idx = pairs[:, 0], pairs[:, 1]
    dists = np.linalg.norm(pts[i_idx] - pts[j_idx], axis=1)
    ww_rgg = 1 + np.rint(99.0 * dists / r).astype(np.int64)
    write_arrays(
        "rgg8_w_500000", "large-synth", n_rgg,
        np.concatenate([i_idx, j_idx]), np.concatenate([j_idx, i_idx]), np.concatenate([ww_rgg, ww_rgg]),
        True, note=f"Random geometric graph in unit square, expected degree 8, both directions, Euclidean weights 1..100; seed {seed}"
    )

    # 2. Weighted 1000x1000 grid with 20% obstacles (n ~ 800,000, m ~ 2.56M)
    rng = np.random.default_rng(seed + 1)
    L = 1000
    free = rng.random((L, L)) >= 0.2
    n_grid = int(free.sum())
    idx = -np.ones((L, L), dtype=np.int64)
    idx[free] = np.arange(n_grid)
    hx = free[:-1, :] & free[1:, :]
    hy = free[:, :-1] & free[:, 1:]
    u1, v1 = idx[:-1, :][hx], idx[1:, :][hx]
    u2, v2 = idx[:, :-1][hy], idx[:, 1:][hy]
    uu = np.concatenate([u1, u2])
    vv = np.concatenate([v1, v2])
    ww = rng.integers(1, 101, size=len(uu), dtype=np.int64)
    write_arrays(
        "grid_w_1000x1000", "large-synth", n_grid,
        np.concatenate([uu, vv]), np.concatenate([vv, uu]), np.concatenate([ww, ww]),
        True, note=f"1000x1000 grid, 20% random obstacles, 4-neighbourhood, both directions, weights 1..100; seed {seed + 1}"
    )

    # 3. Weighted Erdos-Renyi n = 1,000,000, d = 3 (m ~ 3,000,000)
    N = 1_000_000
    rng = np.random.default_rng(seed + 2)
    u = rng.integers(0, N, size=3 * N, dtype=np.int64)
    v = rng.integers(0, N, size=3 * N, dtype=np.int64)
    w = rng.integers(1, 101, size=3 * N, dtype=np.int64)
    write_arrays(
        "er3_w_1000000", "large-synth", N, u, v, w,
        True, note=f"G(n, 3n) weighted digraph, weights 1..100; seed {seed + 2}"
    )

    # 4. Unweighted Planted Hamiltonian n = 1,000,000, d = 4 (m ~ 4,000,000, exact opt = 999,999)
    rng = np.random.default_rng(seed + 3)
    perm = rng.permutation(N)
    pu, pv = perm[:-1], perm[1:]
    eu = rng.integers(0, N, size=3 * N, dtype=np.int64)
    ev = rng.integers(0, N, size=3 * N, dtype=np.int64)
    write_arrays(
        "planted4_u_1000000", "large-synth", N,
        np.concatenate([pu, eu]), np.concatenate([pv, ev]), None,
        False, known=str(N - 1),
        note=f"Planted Hamiltonian path on random permutation plus 3n random arcs; seed {seed + 3}"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    build_snap("gnutella31", "p2p-Gnutella31.txt.gz", "large-snap", False,
               "SNAP p2p-Gnutella31 peer-to-peer network")
    build_snap("slashdot_sign", "soc-sign-Slashdot090221.txt.gz", "large-snap", True,
               "SNAP soc-sign-Slashdot090221 signed network (weights -1/+1)")
    build_snap("epinions_sign", "soc-sign-epinions.txt.gz", "large-snap", True,
               "SNAP soc-sign-epinions signed trust network (weights -1/+1)")
    build_snap("web_google", "web-Google.txt.gz", "large-snap", False,
               "SNAP web-Google hyperlink digraph")
    build_snap("road_pa", "roadNet-PA.txt.gz", "large-road", False,
               "SNAP roadNet-PA Pennsylvania road network")
    build_snap("wiki_talk", "wiki-Talk.txt.gz", "large-snap", False,
               "SNAP wiki-Talk user communication digraph")

    build_go_large()
    build_synthetics()

    man = OUT / "MANIFEST_large.tsv"
    with open(man, "w") as f:
        f.write("name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"Wrote {len(rows)} instances to {man}", flush=True)


if __name__ == "__main__":
    main()
