# LongestSimplePath

Finds long simple paths (no repeated vertices) in large weighted digraphs: given arc weights, possibly negative, it searches for a simple path of maximum total weight. With unit weights this is the longest path problem. It also computes an upper bound, so it can sometimes prove that the path it found is optimal. Paths can optionally be required to start at a given vertex.

A previous version of this code won the Oracle MDC 2015 coding challenge.

## Build

Requirements: a C++20 compiler (tested with GCC 16), CMake ≥ 3.20, and optionally GoogleTest for the tests and Google OR-Tools for CP-SAT (see below).

```sh
cmake -S . -B build -G Ninja        # Release (-O3) by default
ninja -C build
./build/lsp_tests                   # unit tests (needs GoogleTest)
./build/lsp_example                 # minimal library example
```

**Optional: CP-SAT.** If CMake finds Google OR-Tools (tested with 9.15), `lsp` links its constraint solver CP-SAT, and with more than one thread `auto` runs it alongside the local search on small directed graphs (see [below](#threads-and-cp-sat)). CP-SAT is third-party software; without it everything else works the same. The simplest way is Google's prebuilt C++ archive for your system from the [OR-Tools releases](https://github.com/google/or-tools/releases) (e.g. `or-tools_amd64_ubuntu-24.04_cpp_v9.15.6755.tar.gz`; unpack anywhere):

```sh
cmake -S . -B build -G Ninja -DCMAKE_PREFIX_PATH=/path/to/or-tools_..._cpp_v9.15.6755
```

The configure step prints `CP-SAT: using OR-Tools ...` or `CP-SAT: OR-Tools not found`; `lsp solve` reports `cpsat_available` in its output. `-DLSP_WITH_CPSAT=OFF` builds without it even if it is installed.

## Usage

```sh
./build/lsp solve graph.el --path-out best.path       # search for 10 s (the default), write the best path
./build/lsp solve graph.el --time 60 --source 0        # search for 60 s; paths must start at vertex 0
./build/lsp solve graph.el --threads 1                 # one thread (default: all hardware threads)
./build/lsp ap graph.el                                # only the upper bound and the fast initial path
./build/lsp info graph.el                              # size, strong components, condensation depth
./build/lsp_check graph.el best.path                   # verify a path file
```

The search stops at the time limit (`--time`, default 10 s; `--time 0` means no limit), or earlier if the path reaches an upper bound, which proves it optimal. `--seed S` (default 1) fixes the random choices; runs are reproducible only with `--threads 1` and work-based limits (see [`docs/OPTIONS.md`](docs/OPTIONS.md)).

**Input.** By default an edge list with 0-based vertices: a header line `n m`, then one line `u v [w]` per arc (weight 1 if omitted). Other formats, with `--format`:
* `adjlist`: the 1-based adjacency lists of Farnebäck's [Go Game Graphs](https://github.com/GunnarFarneback/GoGameGraphs);
* `snap`: SNAP edge lists with arbitrary vertex ids and `#` comments;
* `dimacs`: `p sp` / `a u v w`.

Parallel arcs are merged (keeping the maximum weight) and loops are ignored.

**Output.** `lsp solve` prints one JSON object. Its fields include:
* `value`, and `check` (`ok` if the returned path was verified);
* `ap_bound`: the upper bound (valid when `ap_certified` and `ap_bound_global` are true);
* `proven_optimal`;
* `threads`, `worker_best` (best value of each local-search thread) and, when CP-SAT ran, `cpsat_status`, `cpsat_value`, `cpsat_bound`;
* `trajectory`: the time and value of every improvement;
* timings and counters;
* with `--print-path`, the path itself.

**Methods.** The default, `--preset auto`, is the recommended method: depth-first search for a first path, the assignment relaxation when it is useful for the graph at hand, and the pseudo-topological local search for the rest of the time (see [How it works](#how-it-works)). Alternatives:

| option | what it is |
|---|---|
| `--preset auto` | **the default**: decides at run time how much of the time limit to spend on the assignment relaxation, restarts the local search when it stagnates, and uses all hardware threads (`--threads`) |
| `--preset ap_pto` | always solves the assignment relaxation to the end first, then the local search with a fixed schedule |
| `--preset pto_ils` | the local search alone, without the assignment relaxation |
| `--preset pto_contest` | the 2016–2018 method. Its schedule was tuned for the Oracle MDC 2015 contest, which allowed 1 second on one graph, and its timers do not grow with `--time`; kept to reproduce the 2016 preprint |
| `--method rdfs`, `greedy`, `gamm` | baselines: randomized DFS, Warnsdorff greedy, the mutation GA of Portugal, Antunes & Rocha (2010) |

Every component can be switched with `--set key=value`; see [`docs/OPTIONS.md`](docs/OPTIONS.md).

### As a library

```cpp
#include "lsp/solver.hpp"

lsp::Digraph g(6, {{0, 1, 3}, {1, 2, 2}, {2, 0, 4}, {2, 3, 1}, {3, 4, 5}, {1, 4, 1}, {4, 5, 2}, {5, 3, -1}});
lsp::SolverOptions opt;
// default-constructed options are the recommended method (preset "auto"), 10 s
opt.time_limit = 1;             // seconds
// opt.source = 0;              // paths must start at vertex 0
lsp::SolveResult res = lsp::solve(g, opt);
// res.best.vertices, res.best.value, res.proven_optimal, res.ap.bound (if res.ap.certified && res.ap.bound_global)
```

Link against the `lsp` CMake target. The full program is [`examples/minimal.cpp`](examples/minimal.cpp).

### Python scripts (`scripts/`)

* `pathcheck.py GRAPH PATHFILE [SOURCE]`: an independent checker sharing no code with the solver (path file: whitespace-separated 0-based vertex ids).
* `verify_ap_bound.py GRAPH [--source s]`: recomputes the upper bound with SciPy, as an independent check of `ap_bound`.
* `hybrid.py GRAPH --time T --seed S --lsp build/lsp [--source s]`: runs `lsp` for a third of the time and then hands its path as a hint to Google's CP-SAT solver (third-party; needs `pip install ortools`) for the rest, on graphs with at most 10⁴ vertices and 10⁵ arcs that are not symmetric. On small random digraphs this finds better paths and can prove optimality. See [CP-SAT](#cp-sat-optional-third-party).
* `cpsat_heuristic.py`: the CP-SAT model used by `hybrid.py`, also usable on its own.

## How it works

A run has three parts. The first is standard; the second and third are what this program contributes. The `auto` preset decides how to split the time limit between them.

### 1. A first path by depth-first search

Depth-first search enumerates simple paths: it extends the current path by an unused neighbour while it can, and backtracks when it is stuck. The program keeps a single path in place (O(n) memory) and stops a search after a number of steps without improvement. What matters is the order in which neighbours are tried. Neighbours that keep more strongly connected components ahead come first, dead ends come last, and among the rest the less connected vertices are used early so that the hubs remain available later in the path. On weighted graphs heavier arcs are tried first. After a forward search, a short prefix is erased and the path is regrown backward from there.

### 2. Local search over pseudo-topological orders

Put the vertices in a line. If we keep only the arcs that go left to right, the graph has no cycles, and a dynamic program finds the heaviest left-to-right path in linear time. Of course this misses every path that has to go right to left somewhere. A *pseudo-topological order* is a line in which every right-to-left arc stays inside one strongly connected component. No simple path can leave a component and come back to it, so only arcs inside a component are ever lost.

The local search keeps its current path left to right in such an order, so the dynamic program always finds a path at least as heavy. To find a better one, it *opens a gap*: it picks a component X and a gap of the path inside X, and moves all vertices of X that are not on the path into that gap. One pass of the dynamic program then sees every detour that leaves the path before the gap, visits some of the moved vertices in their new order, and rejoins the path after it, possibly skipping some path vertices. The moved vertices are ordered by the reverse post-order of a depth-first search started at the vertex before the gap, so that the arcs of the search tree all go left to right.

![Opening a gap in a pseudo-topological order](docs/img/pto.svg)

An iterated local search repeats this until the time limit: it keeps a random piece of the best path, regrows it by depth-first search and improves it again. This part is strong on grids, geometric graphs and the Go game graphs.

### 3. Assignment relaxation and patching

Describe a simple path by what each vertex does: each vertex on the path chooses its successor, the last one chooses "end" (a dummy vertex d, which in turn chooses the first vertex), and each vertex off the path chooses itself. Every vertex is chosen exactly once. If we keep the rule "every vertex chooses once and is chosen once" but drop the requirement that the choices form a single path, we get an assignment problem. Its optimum is one path through d plus some disjoint cycles, and its weight is an upper bound on every simple path, for arbitrary arc weights. The program solves it with Bertsekas' ε-scaling auction algorithm and checks the optimum with an exact integer dual certificate. If the path reaches this bound, it is optimal and the search stops.

The cycles are then *patched* into the path, as in Karp's patching algorithm for the asymmetric travelling salesman problem: an arc of the cycle and an arc of the path are removed and two arcs that join them are added.

![The assignment relaxation and patching](docs/img/ap.svg)

On directed graphs without much symmetry, such as random digraphs, the optimum has only a few cycles and the patched path is close to optimal, typically within a second or two. On symmetric graphs (grids, geometric graphs, undirected graphs given as pairs of arcs) almost every vertex sits on a 2-cycle, the bound is weak and the patched path is useless: there part 2 does the work. The `auto` preset measures the symmetry of the graph and how fast the auction progresses, and limits or skips the relaxation accordingly. On graphs where the relaxation was useful, when the local search stagnates it also restarts from the patched solutions of randomly perturbed assignment problems.

### How `auto` spends the time

`auto` is for a user who knows nothing about the graph and only says how long to search. It never uses a fixed number of seconds: every limit is a fraction of the time limit `T`, or is derived from the size of the graph and from times measured during the run.

1. **Look at the graph** (one pass while loading): is it *symmetric*, i.e. does almost every arc (90 %) have a reverse arc of the same weight, as in grids, road maps and undirected graphs? On such graphs part 3 is of little use.
2. **First path**: depth-first search, for at most 5 % of `T` (usually much less).
3. **Assignment relaxation.** If the graph is small for the time limit (on directed graphs: the auction would finish within 80 % of `T` even at a pessimistic 11 µs per arc on our machine), run it to the end, as `ap_pto` does. Otherwise **probe it**: the auction gets 2 % of `T`. On small and medium graphs it finishes within that, giving an upper bound and a patched path. If not, on symmetric graphs it may continue up to 10 % of `T`, and stops as soon as its progress shows it will not make it; on other graphs, where the relaxation is worth more, it continues while its progress predicts that it will finish within about 40 % of `T` (65 % once it is half done).
4. **Start the local search** from the better of the two paths (if that is the DFS path and it was cut short, the DFS gets up to another 25 % of `T`).
5. **Local search until `T`**, or until a path reaches the upper bound, which proves it optimal. When it stops improving, it changes the size of the piece of the path it keeps (75 %, 30 %, 85 %, 15 %, 50 %, alternating small and large changes). Every 5th unsuccessful round it restarts from a fresh depth-first search. On graphs where the relaxation was useful, every 3rd unsuccessful round it restarts from the patched solution of a randomly perturbed assignment problem, using at most 20 % of the time so far. In every round the gap openings are followed by *rotation–extension*: extend an end of the path while it has a free neighbour, insert free vertices between consecutive path vertices when this gains, and otherwise move an end by a rotation (in any digraph, a rotation that swaps two blocks of the path; Pósa's rotation where every arc has its reverse). On weighted graphs where every arc has its reverse with the same weight, the path plus a dummy vertex is a travelling-salesman tour, and iterated Lin–Kernighan improves it; on weighted graphs, segment swaps and 2-opt polish the result.

#### Threads and CP-SAT

By default `auto` uses all hardware threads; `--threads 1` gives exactly the schedule above.

6. **CP-SAT alongside** (only if built with OR-Tools): on a graph with at most 20 000 vertices and 10⁵ arcs, Google's CP-SAT solves the exact model of the problem (below) from the start, on all threads but one (at most 16). On small directed graphs, given some seconds, it is often the strongest method and can prove optimality. On symmetric graphs it runs on probation: it is strong on sparse random undirected graphs but finds almost nothing on grids and geometric graphs, so at half of the time limit it is stopped, and its threads become helpers, if its best path weighs less than half of the best path so far.
7. **Helpers** on the other threads: once the first local search has ended, they run more rounds of step 5 from the best path so far, each with its own random seed.
8. **Sharing**: every thread (CP-SAT included) reports its paths to a shared incumbent; after every round a local-search thread continues from it if it is heavier. When a path meets a bound (the assignment relaxation's or CP-SAT's), all threads stop.

On our benchmark with 8 threads and 60 s, CP-SAT alongside makes the difference on small directed graphs (up to 31 % heavier paths than with one thread); the helpers change the result by −0.5 % to +1.3 %. On larger graphs the first local search often takes the whole time limit, and the extra threads stay idle. CP-SAT with 16 threads used up to 7 GB of memory on a graph with 8·10⁴ arcs.

The exact rules and their options are in [`docs/OPTIONS.md`](docs/OPTIONS.md#the-rules-of-auto). The constants were chosen on the benchmark in [`benchmarks/`](benchmarks/README.md).

### CP-SAT (optional, third-party)

[CP-SAT](https://developers.google.com/optimization) is a constraint-programming solver by Google (OR-Tools); it is third-party software and not needed to build or run this program. The problem is encoded with its circuit constraint: the cycle through the dummy vertex d is the path, and every other vertex takes a self-loop. When `lsp` is built with OR-Tools, `auto` runs this model on spare threads (above). On small directed graphs (up to about 2·10⁴ vertices) CP-SAT often finds the best paths and can prove optimality; on larger graphs, and on symmetric ones, it rarely finds anything useful in the same time, so it is not started there. The older script `scripts/hybrid.py` (Python, `pip install ortools`) instead runs `lsp` for a third of the time and hands its path to single-threaded CP-SAT as a hint.

## Benchmarks

[`benchmarks/`](benchmarks/README.md) has the generators of the benchmark instances (with hashes to check them), the runner that runs and verifies the experiments, and the best values known for every instance, with stored paths for the records.

## References

* M. Raggi, *Pseudo-topological local search and an assignment relaxation for long simple paths in large digraphs*, [arXiv:1609.07450v4](https://arxiv.org/abs/1609.07450v4) (2026). Describes the current method and the experimental study.
* M. Raggi, *Finding long simple paths in a weighted digraph using pseudo-topological orderings*, [arXiv:1609.07450v1](https://arxiv.org/abs/1609.07450v1) (2016). The original version of the method.
* G. Farnebäck, [Go Game Graphs](https://github.com/GunnarFarneback/GoGameGraphs): large directed longest-path instances with published bounds.
* D. P. Bertsekas, The auction algorithm: a distributed relaxation method for the assignment problem, *Annals of Operations Research* 14 (1988), [doi:10.1007/BF02186476](https://doi.org/10.1007/BF02186476).
* R. M. Karp, A patching algorithm for the nonsymmetric traveling-salesman problem, *SIAM Journal on Computing* 8(4) (1979), [doi:10.1137/0208045](https://doi.org/10.1137/0208045).
* L. Perron and F. Didier, CP-SAT, [OR-Tools](https://developers.google.com/optimization) (Google).

Changes and bug fixes are listed in [`CHANGELOG.md`](CHANGELOG.md).

## License

Apache License 2.0 (see `LICENSE`). Research supported in part by PAPIIT IA106316, UNAM.
