"""LKH-3 as a baseline for the maximum-weight simple path problem, through an exact reduction to the ATSP.

usage: python3 lkh_baseline.py GRAPH.el --time T --seed S [--source s] [--lkh PATH (or env LKH)] [--candidates 10] [--ascent] [--keep DIR]

Reduction (dense, so only for small graphs; the paper uses it for n <= 2500). Nodes: a depot d and, for every vertex v,
two nodes P_v and S_v (ATSP dimension 2n+1). Every vertex is traversed as a pair: P_v -> S_v ("forward", v is on the
path) or S_v -> P_v ("reverse", v is skipped). Transitions between pairs (base costs; M = largest arc weight):
    d   -> P_w : 0                    (the path starts at w; rooted: only w = s)
    d   -> S_w : M                    (empty path, w skipped; not when rooted)
    S_u -> P_w : M - w(uw) if uw is an arc, else INF   (forward u, then forward w: the path uses uw)
    S_u -> S_w : M                    (the path ends at u, w is the first skipped vertex)
    P_u -> S_w : M                    (u skipped, then w skipped)
    P_u -> P_w : INF                  (skipped, then on the path: forbidden, so the path is one segment)
    S_u -> d, P_u -> d : 0
Pair arcs P_v <-> S_v cost 0 and every other arc gets +L with L > (n+1) M, so an optimal tour traverses every pair.
A pair-consistent tour without INF arcs is d, a simple path P with k >= 1 vertices (forward pairs), the n-k skipped
vertices (reverse pairs), d; its cost is (n+1) L + (k-1) M - w(P) + (n-k) M = (n+1) L + (n-1) M - w(P). So a
minimum-cost tour is a maximum-weight path, and every tour decodes to a path (its leading forward pairs).

LKH-3 (built from the official LKH-3.0.10 tarball in .deps/lkh) gets TOTAL_TIME_LIMIT = T for its own run, which
includes reading the instance; writing the input file is not counted (reported as convert_seconds). Settings (chosen on
taio_cumberland and er3_u_2000): MAX_CANDIDATES = 10, no subgradient ascent (it alone takes 132 s on a 2000-vertex
graph and LKH does not interrupt it), and the trivial feasible tour (all vertices skipped) as the initial tour: from
LKH's default initial tour no feasible tour was found within 60 s on er3_u_2000. Output: one JSON line like the solver's (value, path, trajectory, ...); the runner checks the path.
"""
import json, os, re, subprocess, sys, tempfile, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pathcheck import load  # noqa: E402


def arg(name, default=None, cast=str):
    return cast(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def main():
    T0 = time.time()
    g = sys.argv[1]
    T = arg("--time", 60.0, float)
    seed = arg("--seed", 1, int)
    src = arg("--source", None, int)
    lkh = arg("--lkh", os.environ.get("LKH", str(ROOT / ".deps/lkh/LKH-3.0.10/LKH")))  # or the environment variable LKH
    cand = arg("--candidates", 10, int)  # MAX_CANDIDATES (LKH default 5 leaves pairs split; 10 chosen on taio_cumberland)
    ascent = "--ascent" in sys.argv  # subgradient ascent: 132 s of preprocessing alone on a 2000-vertex graph, so off by default
    keep = arg("--keep")
    n, w = load(g)
    M = max(max(w.values()), 1)
    L = (n + 2) * M + 1
    INF = 4 * (n + 2) * M + L
    N = 2 * n + 1
    P = lambda v: 1 + v  # noqa: E731  (0-based matrix index; d = 0)
    S = lambda v: 1 + n + v  # noqa: E731
    base = np.full((N, N), INF, dtype=np.int64)
    idx = np.arange(n)
    # depot
    if src is None:
        base[0, P(idx)] = 0
        base[0, S(idx)] = M
    else:
        base[0, P(src)] = 0
    base[P(idx), 0] = 0
    base[S(idx), 0] = 0
    # skipped -> skipped, path end -> skipped
    base[np.ix_(P(idx), S(idx))] = M
    base[np.ix_(S(idx), S(idx))] = M
    # path arcs
    for (u, v), x in w.items():
        base[S(u), P(v)] = M - x
    C = base + L
    C[P(idx), S(idx)] = 0
    C[S(idx), P(idx)] = 0
    np.fill_diagonal(C, 0)
    if C.max() * 100 >= 2**31 // 2:
        raise SystemExit("costs too large for LKH with PRECISION = 100")
    work = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="lkh_"))
    work.mkdir(parents=True, exist_ok=True)
    prob, par, tour, init = work / "p.atsp", work / "p.par", work / "p.tour", work / "allskip.init"
    # initial tour: the trivial feasible tour (every vertex skipped; rooted: the path (s)), no information about the instance
    order = [0] + ([P(src), S(src)] if src is not None else []) + [x for v in range(n) if v != src for x in (S(v), P(v))]
    init.write_text(f"TYPE : TOUR\nDIMENSION : {N}\nTOUR_SECTION\n" + "\n".join(str(x + 1) for x in order) + "\n-1\nEOF\n")
    with open(prob, "w") as f:
        f.write(f"NAME: lsp\nTYPE: ATSP\nDIMENSION: {N}\nEDGE_WEIGHT_TYPE: EXPLICIT\nEDGE_WEIGHT_FORMAT: FULL_MATRIX\nEDGE_WEIGHT_SECTION\n")
        np.savetxt(f, C, fmt="%d")
        f.write("EOF\n")
    par.write_text(f"PROBLEM_FILE = {prob}\nTOUR_FILE = {tour}\nRUNS = 1\nSEED = {seed}\nMAX_TRIALS = 100000000\n"
                   f"TIME_LIMIT = {T}\nTOTAL_TIME_LIMIT = {T}\nTRACE_LEVEL = 1\nMAX_CANDIDATES = {cand}\n"
                   f"INITIAL_TOUR_FILE = {init}\n" + ("SUBGRADIENT = NO\n" if not ascent else ""))
    convert = time.time() - T0
    t1 = time.time()
    try:
        p = subprocess.run([lkh, str(par)], capture_output=True, text=True, timeout=T + 60)
        out, status = p.stdout, "ok"
    except subprocess.TimeoutExpired as e:
        out, status = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""), "killed"
    lkh_seconds = time.time() - t1
    const = (n + 1) * L + (n - 1) * M  # tour cost = const - w(P) for a feasible pair-consistent tour with k >= 1
    traj = []
    for line in out.splitlines():  # improvements: "* 3: Cost = 12345, Time = 1.23 sec." (cost may be "penalty_cost")
        m_ = re.search(r"Cost = (?:\d+_)?(\d+), Time = ([\d.]+) sec", line)
        if m_:
            c, t = int(m_.group(1)), float(m_.group(2))
            v = const - c
            if 0 <= v and c <= (n + 1) * L + n * M and (not traj or v > traj[-1][1]):
                traj.append([t, v])
    path = []
    if tour.exists():
        ids = []
        sec = False
        for line in tour.read_text().split("\n"):
            if line.startswith("TOUR_SECTION"):
                sec = True
                continue
            if sec:
                x = int(line.split()[0]) if line.strip() else -1
                if x == -1:
                    break
                ids.append(x - 1)
        k = ids.index(0)
        ids = ids[k:] + ids[:k]  # start at the depot
        if len(ids) > 1 and ids[1] > n:  # LKH may report the tour in either direction; the ATSP tour starts d -> P or S
            pass
        i = 1
        while i + 1 < len(ids) and 1 <= ids[i] <= n and ids[i + 1] == ids[i] + n:  # leading forward pairs P_v, S_v
            v = ids[i] - 1
            if path and (path[-1], v) not in w:
                break
            path.append(v)
            i += 2
    value = sum(w[(path[j], path[j + 1])] for j in range(len(path) - 1)) if len(path) > 1 else 0
    if src is not None and (not path or path[0] != src):
        path, value = [src], 0
    if not path:
        path, value = [src if src is not None else 0], 0
    if not traj or traj[-1][1] < value:
        traj.append([lkh_seconds, value])
    if not keep:
        for f_ in (prob, par, tour, init):
            f_.unlink(missing_ok=True)
        work.rmdir()
    print(json.dumps(dict(graph=g, n=n, m=len(w), value=value, num_vertices_path=len(path), check="ok",
                          total_seconds=time.time() - T0, convert_seconds=convert, lkh_seconds=lkh_seconds, lkh_status=status,
                          trajectory=traj, options=dict(method="lkh3", seed=str(seed)), path=path)))


if __name__ == "__main__":
    main()
