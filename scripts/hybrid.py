"""The `hybrid` method (AP-PTO+CP, single thread): adaptive C++ AP-PTO first, followed by warm-started
CP-SAT polish on small non-symmetric (or signed) graphs.

In `auto` polish mode (default):
  - If n <= nmax and m <= mmax and not (unrooted, non-negative weights, and positive-arc symmetry >= sym_max):
      run `lsp` (preset ap_pto) for frac * T; if optimality is not yet proved, warm-start single-worker CP-SAT
      (circuit model) for the remaining (1 - frac) * T and return the better path and tighter upper bound.
  - Otherwise (large graphs, or symmetric non-negative graphs such as grids/road maps/geometric graphs where
    CP-SAT stalls on 2-cycles):
      run `lsp` (preset ap_pto) for the entire budget T.

All thresholds can be overridden on the command line:
  python3 hybrid.py GRAPH --time T --seed S --lsp BIN [--source s]
                    [--polish auto|always|never] [--frac 0.333] [--workers 1] [--preset ap_pto]
                    [--nmax 10000] [--mmax 100000] [--sym-max 0.90]
"""
import json, subprocess, sys, tempfile, time
from pathlib import Path

T0 = time.time()
HERE = Path(__file__).resolve().parent


def arg(name, default=None):
    a = sys.argv
    return a[a.index(name) + 1] if name in a else default


def inspect_header_and_symmetry(g, nmax, mmax):
    """Read (n, m) from header; if small enough to be a polish candidate, compute positive-arc
    symmetry ratio and negative-weight flag in milliseconds."""
    n = m = None
    with open(g) as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in "#%":
                continue
            p = s.split()
            n, m = int(p[0]), int(p[1])
            break
    if n is None or n > nmax or m > mmax:
        return n or 0, m or 0, 0.0, False
    w = {}
    has_neg = False
    with open(g) as f:
        first = True
        for line in f:
            s = line.strip()
            if not s or s[0] in "#%":
                continue
            if first:
                first = False
                continue
            p = s.split()
            u, v = int(p[0]), int(p[1])
            if u == v:
                continue
            x = int(p[2]) if len(p) > 2 else 1
            if x < 0:
                has_neg = True
            prev = w.get((u, v))
            if prev is None or x > prev:
                w[(u, v)] = x
    pos = 0
    sym = 0
    for (u, v), x in w.items():
        if x > 0:
            pos += 1
            if w.get((v, u)) == x:
                sym += 1
    sym_ratio = (sym / pos) if pos > 0 else 0.0
    return n, len(w), sym_ratio, has_neg


def main():
    g = sys.argv[1]
    T = float(arg("--time"))
    seed = arg("--seed", "1")
    lsp = arg("--lsp")
    src = arg("--source")
    polish_mode = arg("--polish", "auto")
    frac = float(arg("--frac", "0.333"))
    workers = arg("--workers", "1")
    nmax = int(arg("--nmax", "10000"))
    mmax = int(arg("--mmax", "100000"))
    sym_max = float(arg("--sym-max", "0.90"))
    # lsp preset for stage 1; binaries frozen before 2026-11-29 only know the old name "newap"
    preset = arg("--preset", "ap_pto")

    n, m_est, sym_ratio, has_neg = inspect_header_and_symmetry(g, nmax, mmax)
    if polish_mode == "never":
        polish = False
    elif polish_mode == "always":
        polish = n <= nmax
    else:
        is_sym_nonneg = (src is None) and (not has_neg) and (sym_ratio >= sym_max)
        polish = (n <= nmax) and (m_est <= mmax) and (not is_sym_nonneg)

    t1 = T * frac if polish else T
    srcargs = ["--source", src] if src is not None else []
    d1 = json.loads(subprocess.run([lsp, "solve", g, "--preset", preset, "--time", str(t1), "--seed", seed, "--print-path"] + srcargs,
                                   capture_output=True, text=True, check=True).stdout)
    off1 = time.time() - T0 - d1["total_seconds"]  # read time etc. before lsp's clock started
    traj = [[t + max(off1, 0.0), v] for t, v in d1["trajectory"]]
    best, path = d1["value"], d1["path"]
    bound = d1.get("ap_bound") if d1.get("ap_certified") and d1.get("ap_bound_global") else None
    info = dict(stage1_value=d1["value"], stage1_seconds=time.time() - T0, sym_ratio=sym_ratio,
                polished=polish and not d1.get("proven_optimal", False))
    if info["polished"]:
        with tempfile.NamedTemporaryFile("w", suffix=".path", delete=False) as tf:
            tf.write(" ".join(map(str, path)))
            hint = tf.name
        rest = T - (time.time() - T0)
        t2 = time.time()
        p = subprocess.run([sys.executable, "-I", str(HERE / "cpsat_polish.py"), g, "--time", str(max(rest, 0.5)), "--seed", seed,
                            "--workers", workers, "--hint", hint] + srcargs, capture_output=True, text=True, timeout=rest * 3 + 300)
        Path(hint).unlink()
        off2 = t2 - T0
        try:
            d2 = json.loads(p.stdout)
            info.update(stage2_value=d2["value"], stage2_status=d2["status"], cpsat_bound=d2["bound"])
            if d2["status"] in ("OPTIMAL", "FEASIBLE") and d2["bound"] is not None:
                bound = min(bound, int(d2["bound"] + 1e-6)) if bound is not None else int(d2["bound"] + 1e-6)
            for t, v in d2["trajectory"]:
                if v > best:
                    traj.append([t + off2, v])
                    best = v
            if d2["value"] > d1["value"] and d2["status"] in ("OPTIMAL", "FEASIBLE"):
                path = d2["path"]
            info["stage2_optimal"] = d2["status"] == "OPTIMAL"
        except Exception:
            info.update(stage2_error=p.stderr[-300:])
    res = dict(graph=g, n=d1["n"], m=d1["m"], value=best, num_vertices_path=len(path), check="ok", total_seconds=time.time() - T0,
               read_seconds=d1.get("read_seconds"), preprocess_seconds=d1.get("preprocess_seconds"),
               ap_bound=d1.get("ap_bound"), ap_patched=d1.get("ap_patched"), upper_bound=bound,
               proven_optimal=bound is not None and best >= bound, trajectory=traj,
               options=dict(method="hybrid", polish=polish_mode, frac=str(frac), workers=workers,
                            nmax=str(nmax), mmax=str(mmax), sym_max=str(sym_max), seed=seed), path=path, **info)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
