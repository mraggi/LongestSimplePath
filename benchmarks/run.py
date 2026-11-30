"""Generic, resumable experiment runner.

An experiment is a JSON spec (benchmarks/specs/<name>.json):
  {"name": ..., "time": seconds, "seeds": [..], "jobs": k,
   "instances": [names in benchmarks/instances] or "@family:<family>" entries,
   "methods": {"label": ["--method", "classic", "--set", "k=v", ...], ...}}
Each run executes `build/lsp solve` with --time/--seed (+ --source from the manifest for
rooted instances), checks the returned path with the independent pathcheck.py, and appends one
JSON line to benchmarks/results/<name>/runs.jsonl. Already finished (instance, method, seed) triples are skipped.

Optional "cpus": [logical CPU ids] in the spec pins every run to one of these CPUs (taskset -c), one run per CPU at a time
(jobs = number of CPUs); the CPU is recorded in the run's "cpu" field. An entry may also be a CPU list such as "0-7,10-15"
(one multi-threaded run on those CPUs). Optional "memmax" (e.g. "32G") runs every process in a systemd user scope with
that memory limit (no swap), so that a run that needs more is killed alone instead of triggering the system OOM killer.

usage: python3 benchmarks/run.py benchmarks/specs/<name>.json [--jobs k] [--dry] [--shard i/k]
(--shard i/k runs the i-th of k interleaved parts and writes runs.iofk.jsonl; analysis reads runs*.jsonl)
"""
import json, queue, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from pathcheck import check  # noqa: E402

LSP = ROOT / "build" / "lsp"
CPU_POOL = None  # queue of free logical CPUs when the spec pins runs ("cpus")
MEMMAX = None  # per-run memory limit ("memmax")
STORE_PATHS = False  # store the verified paths gzipped in results/<exp>/paths ("store_paths")


def manifest():
    rows = {}
    for f in sorted((ROOT / "benchmarks" / "instances").glob("MANIFEST*.tsv")):
        lines = f.read_text().strip().split("\n")
        hdr = lines[0].split("\t")
        for l in lines[1:]:
            r = dict(zip(hdr, l.split("\t")))
            rows[r["name"]] = r
    return rows


def expand(spec, man):
    out = []
    for x in spec["instances"]:
        if x.startswith("@family:"):
            fam = x.split(":", 1)[1]
            out += [k for k, r in man.items() if r["family"] == fam]
        else:
            out.append(x)
    return out


def run_one(inst, label, args, seed, tlimit, man, outdir):
    g = ROOT / "benchmarks" / "instances" / f"{inst}.el"
    src = man[inst].get("source", "")
    py = sys.executable  # the Python that runs this script (needs ortools for CP-SAT)
    if args and args[0] == "@cpsat":  # CP-SAT as an anytime baseline (Python), args: ["@cpsat", workers]
        cmd = [py, str(ROOT / "scripts/cpsat_heuristic.py"), str(g),
               "--time", str(tlimit), "--seed", str(seed), "--workers", args[1]]
    elif args and args[0] == "@hybrid":  # ap_pto then hinted CP-SAT (Python driver), args: ["@hybrid", key, value, ...]
        cmd = [py, str(ROOT / "scripts/hybrid.py"), str(g),
               "--time", str(tlimit), "--seed", str(seed), "--lsp", str(outdir / "bin" / "lsp")] + args[1:]
    elif args and args[0] == "@lkh":  # LKH-3 through the exact ATSP reduction (Python driver), args: ["@lkh", option, ...]
        cmd = [py, str(ROOT / "scripts/lkh_baseline.py"), str(g), "--time", str(tlimit), "--seed", str(seed)] + args[1:]
    else:
        cmd = [str(outdir / "bin" / "lsp"), "solve", str(g), "--time", str(tlimit), "--seed", str(seed), "--print-path"] + args
    if src != "":
        cmd += ["--source", src]
    cpu = CPU_POOL.get() if CPU_POOL is not None else None
    if cpu is not None:
        cmd = ["taskset", "-c", str(cpu)] + cmd  # children (lsp inside hybrid.py) inherit the affinity
    if MEMMAX is not None:
        cmd = ["systemd-run", "--user", "--scope", "-q", "-p", f"MemoryMax={MEMMAX}", "-p", "MemorySwapMax=0"] + cmd
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=tlimit * 3 + 600)
    finally:
        if cpu is not None:
            CPU_POOL.put(cpu)
    try:
        d = json.loads(p.stdout)
    except Exception:
        return dict(instance=inst, method=label, seed=seed, time=tlimit, error=p.stderr[-500:], cmd=" ".join(cmd), cpu=cpu)
    ok, val, msg = check(str(g), d["path"], int(src) if src != "" else None)
    path_file = None
    if STORE_PATHS and ok and val == d["value"]:  # keep the verified path as a certificate (spec "store_paths": true)
        import gzip
        (outdir / "paths").mkdir(exist_ok=True)
        path_file = outdir / "paths" / f"{inst}.{label}.s{seed}.path.gz"
        with gzip.open(path_file, "wt") as pf:
            pf.write(" ".join(map(str, d["path"])) + "\n")
    d.pop("path")
    d.pop("graph")
    rec = dict(instance=inst, method=label, seed=seed, time=tlimit, value=d["value"], pycheck=msg, pyvalue=val,
               wall=time.time() - t0, **{k: v for k, v in d.items() if k not in ("value",)})
    if cpu is not None:
        rec["cpu"] = cpu
    if path_file is not None:
        rec["path_file"] = str(path_file.relative_to(ROOT))
    if not ok or val != d["value"]:
        rec["ERROR"] = f"checker mismatch: {msg} {val} vs {d['value']}"
    return rec


def main():
    spec = json.loads(Path(sys.argv[1]).read_text())
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else spec.get("jobs", 20)
    if spec.get("cpus"):
        global CPU_POOL
        CPU_POOL = queue.Queue()
        for c in spec["cpus"]:
            CPU_POOL.put(c)
        jobs = len(spec["cpus"])
    if spec.get("store_paths"):
        global STORE_PATHS
        STORE_PATHS = True
    if spec.get("memmax"):
        global MEMMAX
        MEMMAX = spec["memmax"]
    man = manifest()
    # "outdir": add runs to an existing experiment (its frozen bin/lsp is used); the runs go to
    # runs.<name>.jsonl and the spec to spec.<name>.json, so the original spec.json is kept
    into = spec.get("outdir")
    outdir = ROOT / "benchmarks" / "results" / (into or spec["name"])
    outdir.mkdir(parents=True, exist_ok=True)
    shard = sys.argv[sys.argv.index("--shard") + 1] if "--shard" in sys.argv else None
    sub = sys.argv[sys.argv.index("--subshard") + 1] if "--subshard" in sys.argv else None
    fname = "runs" + ("." + spec["name"] if into else "") + ("" if shard is None else "." + shard.replace("/", "of")) + ("" if sub is None else ".s" + sub.replace("/", "of"))
    out = outdir / (fname + ".jsonl")
    done = set()
    for f in outdir.glob("runs*.jsonl"):
        for l in f.read_text().splitlines():
            r = json.loads(l)
            if "error" not in r:
                done.add((r["instance"], r["method"], r["seed"]))
    insts = expand(spec, man)
    tasks = [(i, lab, a, s) for s in spec["seeds"] for i in insts for lab, a in spec["methods"].items()]
    if shard is not None:  # deterministic split of the full task list: --shard i/k
        si, sk = map(int, shard.split("/"))
        tasks = [t for idx, t in enumerate(tasks) if idx % sk == si]
    if sub is not None:  # further split of a shard: --subshard j/l
        sj, sl = map(int, sub.split("/"))
        tasks = [t for idx, t in enumerate(tasks) if idx % sl == sj]
    tasks = [t for t in tasks if (t[0], t[1], t[3]) not in done]
    print(f"{len(tasks)} runs to do ({len(done)} done), {jobs} in parallel, ~{len(tasks) * spec['time'] / jobs / 3600:.2f} h", flush=True)
    if "--dry" in sys.argv:
        return
    (outdir / (f"spec.{spec['name']}.json" if into else "spec.json")).write_text(json.dumps(spec, indent=1))
    # freeze the binary used by this experiment (rebuilding during a run must not change it)
    import shutil
    (outdir / "bin").mkdir(exist_ok=True)
    if not (outdir / "bin" / "lsp").exists():
        shutil.copy2(LSP, outdir / "bin" / "lsp")
        commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "src", "include", "apps"], capture_output=True, text=True).stdout.strip()
        (outdir / "BINARY_VERSION").write_text(f"commit {commit}{' (+uncommitted changes in src/, include/ or apps/)' if dirty else ''}\n")
    with ThreadPoolExecutor(jobs) as ex, open(out, "a") as f:
        futs = [ex.submit(run_one, i, lab, a, s, spec["time"], man, outdir) for i, lab, a, s in tasks]
        for k, fu in enumerate(futs):
            r = fu.result()
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(k + 1, r["instance"], r["method"], r["seed"], r.get("value"), r.get("pycheck"), r.get("ERROR", ""), flush=True)


if __name__ == "__main__":
    main()
