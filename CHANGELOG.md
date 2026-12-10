# Changelog

## 2026: C++20 rewrite

The code was rewritten from scratch in C++20. The 2016–2018 version is in the git history (last commit 7bc5804).

### New
* **Rotation–extension, iterated Lin–Kernighan and CP-SAT on probation** (2026-12-07/08). In `auto`, every round of the local search now follows the gap openings by rotation–extension (extensions, insertions of one or two free vertices, directed rotations that swap two blocks of the path, Pósa rotations on symmetric graphs; annealed acceptance on weighted graphs), then, on weighted graphs whose arcs all have a reverse of the same weight, iterated Lin–Kernighan on the path closed into a tour by a dummy vertex, and on weighted graphs a polish by segment swaps and 2-opt (`local_search=pto+re`, `re_*`, `lk*`, `re_polish`). With more than one thread, CP-SAT also runs on small symmetric graphs, on probation: at half of the time limit it is stopped, and its threads become helpers, if its best path is below half of the best path so far (`cpsat_probation`, `cpsat_probation_ratio`). On the random graphs with many opposite arcs, where LKH-3 and CP-SAT had found heavier paths than `auto`, no method we compared is now significantly ahead of `auto` with 8 threads (by more than 1 % with p < 0.05). New generators: `benchmarks/generators/make_density.py` (random digraphs of five models, average out-degree 2 to 256) and `make_cycles.py` (random graphs with many cycles).
* **Threads and CP-SAT** (2026-11-30). `auto` uses all hardware threads by default (`--threads K`; `--threads 1` is the sequential schedule). If the program is built with Google OR-Tools (optional), CP-SAT solves the exact circuit model alongside the local search on small directed graphs (non-symmetric, n ≤ 2·10⁴, m ≤ 10⁵), sharing paths and bounds; on other graphs the extra threads run helper local searches from the best path. All threads stop when a path meets a bound.
* **Default `--preset auto`.** Decides at run time how to spend the time limit: a quick depth-first search, then the assignment relaxation, limited or skipped according to the symmetry of the graph and the measured speed of the auction, then the iterated local search, which varies the size of the kept piece of the path and restarts from perturbed assignment solutions when it stagnates. Also the default of a default-constructed `SolverOptions`.
* **Assignment relaxation.** Gives an upper bound valid for arbitrary weights and a starting path, obtained by patching the cycles of the assignment. It is solved by an ε-scaling auction and its optimality is checked with an exact integer dual certificate. The solver stops with a proof of optimality when the path reaches the bound. `--preset ap_pto` always solves it to the end before the local search.
* **Pseudo-topological local search.** The free vertices of a strongly connected component are ordered by the reverse post-order of a depth-first search started next to the gap, instead of the randomized "heuristic sort". This is the main improvement on geometric graphs, grids and Go game graphs.
* **Anytime iterated local search** (`--preset pto_ils` without the relaxation):
  * deterministic, work-based stopping rules;
  * runs until a time limit;
  * heavier arcs first on weighted graphs;
  * every non-trivial component is opened;
  * the whole graph is searched, not only its largest weakly connected component.
* **Rooted variant** (`--source s`).
* **Command-line tools** `lsp` and `lsp_check`, reading edge lists, Go Game Graphs adjacency lists, SNAP and DIMACS files.
* **Verification and baselines:**
  * an independent path checker (`lsp_check`, `scripts/pathcheck.py`);
  * an independent SciPy check of the bound (`scripts/verify_ap_bound.py`);
  * unit tests;
  * baselines: randomized DFS, Warnsdorff greedy, the mutation GA of Portugal, Antunes & Rocha (2010);
  * a CP-SAT hybrid for small graphs (`scripts/hybrid.py`);
  * a Pósa rotation baseline for symmetric graphs: the iterated local search with rotations, extensions and insertions of one or two free vertices instead of gap openings (`--preset pto_ils --set local_search=rot`);
  * LKH-3 through an exact reduction to the asymmetric TSP, for graphs with a few thousand vertices (`scripts/lkh_baseline.py`; needs an LKH-3 binary: `--lkh PATH` or the environment variable `LKH`).
* **Benchmarks** (`benchmarks/`): instance generators with the hash of every instance, the experiment runner and the benchmark specifications.
* Every component can be switched off for experiments (`--set key=value`, see `docs/OPTIONS.md`). The 2016–2018 method is available as `--preset pto_contest`.

### Bugs of the 2018 code fixed
1. The first vertex of every path produced by the improvement phase was dropped from the returned path, although its arc was counted in the reported weight. The reported value was therefore too high by one arc.
2. A stale parent pointer in the dynamic program could produce invalid paths (consecutive vertices not joined by an arc). This happened in all runs on the Bitcoin trust graph (weights 1–10) and in some runs on a Gnutella graph (unit weights).
3. The incrementally maintained maximum ignored the unchanged prefix of the order in one case.

Every returned path is now verified (`check` field of the output).

## 2015–2018
Original version, written for the Oracle MDC 2015 coding challenge and described in arXiv:1609.07450.
