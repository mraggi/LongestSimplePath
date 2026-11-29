"""Open GoGameGraphs instances ("go-open" family): every board graph with 10-12 nodes listed in the
GoGameGraphs README (data/external/GoGameGraphs_README.md, downloaded 2026-11-25) whose longest path
from the empty position is still open (an interval [lower, upper]; lower = 0 means "no serious
attempt"). The game graphs are generated with our gogame.py and the node/arc counts are checked
against the README; any mismatch aborts.

Writes benchmarks/instances/go_<id>.el and benchmarks/instances/MANIFEST_goopen.tsv (same columns as MANIFEST.tsv;
the experiment runner reads MANIFEST*.tsv). Deterministic.

usage: python3 benchmarks/generators/make_go_open.py [--max-nodes N]
"""
import hashlib, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmarks" / "instances"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from gogame import game_graph, board_from_id  # noqa: E402


README = ROOT / "benchmarks/external/GoGameGraphs_README.md"
README_URL = "https://raw.githubusercontent.com/GunnarFarneback/GoGameGraphs/master/README.md"


def open_rows():
    if not README.exists():  # the table of graphs and published bounds of Farnebaeck's collection
        import urllib.request
        README.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(README_URL, README)
    rows = []
    for line in README.read_text().splitlines():
        p = [x.strip() for x in line.split("|")]
        if len(p) < 7 or not re.fullmatch(r"\d+", p[0]):
            continue
        m = re.search(r"\[(\d+),\s*(\d+)\]", p[6])
        if not m or int(p[2]) < 10:
            continue
        rows.append(dict(gid=int(p[0]), bn=int(p[2]), be=int(p[3]), n=int(p[4]), m=int(p[5]),
                         lo=int(m.group(1)), hi=int(m.group(2))))
    return rows


def main():
    maxn = int(sys.argv[sys.argv.index("--max-nodes") + 1]) if "--max-nodes" in sys.argv else 10**9
    man = ["name\tfamily\tn\tm\tweighted\tsource\tknown\tsha256_16"]
    for r in open_rows():
        if r["n"] > maxn:
            continue
        n, arcs = game_graph(r["gid"])
        nb, adj = board_from_id(r["gid"])
        be = sum(len(a) for a in adj) // 2
        if (nb, be, n, len(arcs)) != (r["bn"], r["be"], r["n"], r["m"]):
            sys.exit(f"MISMATCH {r['gid']}: generated {(nb, be, n, len(arcs))}, README {r}")
        name = f"go_{r['gid']}"
        path = OUT / f"{name}.el"
        with open(path, "w") as f:
            f.write(f"# {name}: go-open. GoGameGraphs id {r['gid']} ({nb}-node board), longest path from vertex 0 "
                    f"(empty position); README interval [{r['lo']}, {r['hi']}] (lower 0 = no serious attempt)\n")
            f.write(f"{n} {len(arcs)}\n")
            for u, v in arcs:
                f.write(f"{u} {v}\n")
        h = hashlib.sha256(path.read_bytes()).hexdigest()[:16]
        man.append(f"{name}\tgo-open\t{n}\t{len(arcs)}\tno\t0\t[{r['lo']},{r['hi']}]\t{h}")
        print(name, nb, be, n, len(arcs), f"[{r['lo']},{r['hi']}]", "OK", flush=True)
    (OUT / "MANIFEST_goopen.tsv").write_text("\n".join(man) + "\n")


if __name__ == "__main__":
    main()
