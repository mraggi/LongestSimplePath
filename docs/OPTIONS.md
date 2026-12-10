# Methods, presets and options of `lsp solve`

## Methods (`--method`)

* `classic` — the 2018 schedule (paper v3 + code): 10 parameter sets; for each, forward DFS from 5 starts (ranked/random alternating) + erase 16 + backward DFS, then a PTO search; the same backward; a final PTO search. DFS runs stop after 0.1 s without improvement, PTO searches after 4 s without improvement (both configurable, also as work counts). It does **not** reproduce the 2018 reporting bugs (see `notes/understanding.md` §3); everything else is faithful, including the quirks that can be switched off (`symmetric_in`, `in_score_typo`, `faithful_backward_greedy`, `largest_wcc`).
* `ils` — anytime iterated local search built from the same components: DFS construction, PTO improvement, then repeatedly keep a random window of the incumbent (`ils_keep` fraction), re-extend it by DFS both ways and re-run the PTO search; accept if not worse. Runs until `--time` (or `ils_rounds` rounds). With `ap_init=1` it also uses the assignment relaxation (`src/ap.cpp`: ε-scaling auction with an exact integer dual certificate) and cycle patching (`patch_ap`), stopping immediately whenever a path reaches the certified bound. Under `--preset auto` (**the default**), stage budgets and restart strategies are chosen dynamically from fast runtime probes and stagnation feedback rather than fixed timers.
* `rdfs` — baseline: randomized DFS with random adjacency order and restarts from random vertices after `rdfs_steps` (default 10n) steps without improvement.
* `greedy` — baseline: repeated randomized Warnsdorff greedy (choose the free neighbour with fewest free continuations; dead ends last; heaviest arc first on weighted graphs), extending the tail and then the head.
* `gamm` — baseline: the mutation-based GA (GAMM) of Portugal, Antunes & Rocha (IEEE SMC 2010), re-implemented from the paper: degree-biased random initial paths grown in both directions, mutation = cut the path at a distance given by the adaptive perturbation pressure and regrow it (avoiding the old successor) at either end, duplicate removal, elitism (`ga_elite`), roulette selection, restart after `ga_stagnation` generations without improvement. Adaptation to digraphs: forward regrowth uses out-arcs/out-degrees, regrowth at the start uses in-arcs/in-degrees (the undirected original flips the path instead).

Rooted variant (`--source s`): paths must start at s. The graph is restricted to the vertices reachable from s, the in-arcs of s are removed, the DFS only starts at s, the DP only extends values reachable from s, and in the assignment relaxation the dummy vertex is forced to choose s.

## Presets

* `--preset auto` (**the default**, with `--time 10` and all hardware threads) — for a user who knows nothing about the graph: it decides at run time, from quick probes and from stagnation, how to spend the time limit, and uses the threads it is given (`--threads`). Its rules are below.
* `--preset ap_pto` — fixed specialist (`--preset pto_ils` + `ap_init=1`, `ap_mode=always`, `ap_time_frac=1`, `dfs_first=0`, `escalate_ils=0`, `ap_restarts=0`): solves the exact assignment relaxation to completion first, patches its cycles, runs guided DFS, and improves the better start with fixed-window (`ils_keep=0.5`) PTO-ILS.
* `--preset pto_ils` — pure combinatorial specialist (`ap_init=0`, `ap_mode=off`): `method=ils`, `border=dfs`, `heavy_first=1`, `symmetric_in=1`, `in_score_typo=0`, `faithful_backward_greedy=0`, `largest_wcc=0`, `skip_block=1`, `min_free=1`, `dfs_steps=100000` without time rule, `pto_passes=3` without time rule.
* `--preset pto_contest` — the 2016–2018 method (`method=classic` with the values in the table below, faithful to the 2018 version of this code, commit 7bc5804). Its schedule was tuned for the Oracle MDC 2015 contest, which allowed exactly 1 second on one graph: 10 parameter sets, DFS bursts stopped after 0.1 s and PTO searches after 4 s without improvement. These timers do not grow with `--time`, so with long time limits or on very large graphs it says little about what the PTO local search can do; `pto_ils` is the same local search with an anytime schedule. Kept to reproduce the 2016 preprint.

A preset resets all algorithmic options while preserving `--time`, `--seed`, `--source` and `--threads`; pass `--preset` before any `--set key=value` overrides.

### The rules of `auto`

`auto` is meant for a user who knows nothing about the graph and only says how long to search (`--time T`). It never uses fixed numbers of seconds: every limit is a fraction of `T`, or is derived from the size of the graph and from times it measures during the run. The numbers below are the defaults; each has an option.

**Before searching** (one pass over the arcs while loading): `ρ` = share of the positive-weight arcs `u→v` whose reverse arc `v→u` exists with the same weight. The graph counts as *symmetric* if `ρ ≥ 0.9` (`ap_sym_threshold`), no arc weight is negative, and no start vertex is given. On symmetric graphs the assignment relaxation falls apart into 2-cycles and is of little use.

1. **First path** (at most 5 % of `T`, `dfs_time_frac`): guided depth-first search forward and backward. It usually stops much earlier, when it stops improving.
2. **Assignment relaxation.** *Small enough for the time limit:* on a non-symmetric graph, if the auction would finish within 80 % of `T` (`ap_commit_frac`) even at a pessimistic 11 µs per arc (`ap_arc_seconds`, the slowest per-arc time on the main benchmark on our machine; set it to 0 to disable), it is run to the end, as `ap_pto` does. *Otherwise, a probe* (`ap_mode=probe`): the auction runs freely for 2 % of `T` (`ap_probe_frac`, at least 2 ms). On small and medium graphs it finishes inside this window. Otherwise:
   * on a symmetric graph it may use up to 10 % of `T` (`ap_sym_frac`), and is abandoned as soon as, after its second phase or later, the remaining phases would not end within that (at the duration of the last phase each);
   * on other graphs it continues while it looks affordable: it is abandoned if its first ε-scaling phase alone takes more than `0.4·T / max(2, P/2)` (`P` = predicted number of phases), if the time per finished phase extrapolates to more than `1.8 × 0.4·T`, or if it reaches `0.4·T` (`ap_time_frac`) before half of the phases are done; once half are done it may run until `0.65·T`.

   If it finishes, its value is a certified upper bound (the search stops as soon as a path reaches it) and its cycles are patched into a path.
3. **Starting point**: the heavier of the patched path and the DFS path. If it is the DFS path and the DFS was cut short at 5 % of `T`, the DFS continues for up to another 25 % of `T`.
4. **Local search until `T`** (or until a path reaches the bound). Each round keeps a piece of the current path, regrows it by DFS at both ends and improves it by gap openings. Let `k` be the number of rounds since the best path last improved:
   * the kept piece is 50 % of the path while it improves; when it stagnates, it cycles through 75 %, 30 %, 85 %, 15 %, 50 % (`escalate_ils`), alternating gentle and drastic changes;
   * every 3rd stagnant round, if the relaxation was useful (solved, graph not symmetric, patched path at least ¼ of the best path or negative weights present), it re-solves the assignment problem with randomly perturbed weights (0–25 % jitter), patches it, and continues from that path (`ap_restarts`). This is skipped if such restarts have already used 20 % of the elapsed time, or if the first auction took more than 5 % of the remaining time;
   * otherwise every 5th stagnant round, the piece is replaced by a fresh depth-first search;
   * every 4th round the neighbour order of the DFS changes;
   * after the gap openings, every round runs rotation–extension (`local_search=pto+re`): the path is extended at either end while an end has a free neighbour, free vertices or pairs are inserted between consecutive path vertices when this gains, and otherwise a random rotation moves an end (directed rotations that swap two blocks of the path in any digraph; Pósa's one-arc rotations on graphs where every arc has its reverse with the same weight). On weighted graphs a rotation that loses `d` is accepted with probability `exp(-d / θ)`, `θ` = 0.25 × the mean positive arc weight (`re_temp`); it stops after 20 000 rotations without a heavier path (`re_max`);
   * on weighted graphs where every arc has its reverse with the same weight (fully symmetric, unrooted), iterated Lin–Kernighan follows (`lk`): the path plus a dummy vertex joined to every vertex by weight 0 is a travelling-salesman tour; Lin–Kernighan chains of up to 50 moves (`lk_depth`), double-bridge kicks kept if the tour is not lighter, until as many kicks as the path has vertices bring no heavier tour (`lk_stall`);
   * on weighted graphs a polish follows (`re_polish`): segment swaps `A B C D → A C B D` (any digraph) and 2-opt (symmetric graphs) while they gain, with the 10 heaviest out- and in-arcs of each vertex as candidates (`re_cand`).

**Threads** (`--threads K`, default: all hardware threads; `--threads 1` is exactly the sequential schedule above):

5. **CP-SAT alongside** (only if compiled in): on a graph with at most 20 000 vertices (`cpsat_max_n`) and 10⁵ arcs (`cpsat_max_m`), CP-SAT solves the exact circuit model from the start with all threads but one, at most 16 (`cpsat_workers`). It gets no starting path: in our tests a hint from the local search often made it worse. On small directed graphs, given enough time, it is often the strongest method (proving optimality within seconds on many of them); on larger graphs it is hopeless, which is why it is not started there. On symmetric graphs (ρ ≥ 0.9, whether or not a start vertex is given) it runs *on probation*: it is strong on sparse random undirected graphs but finds almost nothing on grids and geometric graphs, so at half of `T` (`cpsat_probation`) it is stopped, and its threads become helpers, if its best path weighs less than half of the best path found so far (`cpsat_probation_ratio`).
6. **Helpers**: the threads not given to CP-SAT (`ls_threads`) wait until the first local search on the starting path has ended, then run more rounds of step 4 from the best path so far, each with its own seed.
7. **Sharing**: every path found by any thread (CP-SAT included) goes to a shared incumbent; after every round each local-search thread continues from it if it is heavier (`share_after`). When a path reaches a certified bound (the assignment relaxation or CP-SAT's), all threads stop.

We also tried independent searches with different seeds and searches with random DFS orders or other orders of the free vertices; they were no better than the helpers. On the benchmark with 8 threads at 60 s against one thread, CP-SAT alongside is what makes the difference: on small directed graphs it gains up to 31 % (the Bitcoin graphs) and often proves optimality. The helpers change the result by −0.5 % to +1.3 %. On graphs with 2·10⁴ or more vertices where CP-SAT does not run, the first local search often takes the whole time limit, so the other threads stay idle. Memory: CP-SAT with 16 threads used up to 7 GB on a graph with 8·10⁴ arcs.

The constants were chosen while looking at the benchmark results (`benchmarks/`).

## Options (`--set key=value`)

The column gives the value under `--preset pto_contest`; the presets `auto`, `ap_pto` and `pto_ils` change only the keys listed above.

| key | `pto_contest` value | meaning |
|---|---|---|
| `largest_wcc` | 1 | keep only the largest weakly connected component (2018) |
| `rank` / `degree_rules` | 1 / 1 | rules 1 and 2–3 of the vertex orders |
| `score` | `low` | `low`, `high`, `random`, `none` |
| `symmetric_in` | 0 | 1 = mirror the out-order for the in-order (2018 sorts in-rank ascending) |
| `in_score_typo` | 1 | 1 = 2018 in-score (a3 added to a7) |
| `weighted_scores` | 0 | walk weights instead of walk counts |
| `heavy_first` | 0 | sort every adjacency list by arc weight (heaviest first), the vertex order breaking ties; no effect with unit weights |
| `param_restarts`, `params` | 10, `2018` | parameter sets: `2018` (P0, P1, random), `fixed`, `random` |
| `fwd_starts`, `bwd_starts`, `erase` | 5, 3, 16 | DFS starts and vertices erased before searching the other direction |
| `backward`, `other_direction`, `ranked_starts` | 1, 1, 1 | |
| `faithful_backward_greedy` | 1 | 2018: extend the back greedily before a backward DFS |
| `dfs_seconds`, `dfs_steps` | 0.1, 0 | DFS stops after this much time / these many steps without improvement |
| `pto`, `pto_each_dfs` | 1, 1 | PTO phase at all; after each DFS (else only at the end) |
| `pto_mode` | `open` | `open` (edge opening) or `reimpose` (fresh random PTO + imposition only, paper §3.2.1) |
| `pto_seconds`, `pto_passes` | 4, 0 | PTO search stops after this much time / opening passes without improvement |
| `pto_incremental` | 1 | incremental DP (0 = recompute from position 0; speed ablation) |
| `skip_block`, `min_free` | 4, 4 | blocks of size ≤ skip_block or with fewer than min_free free vertices are not opened |
| `border` | `first` | ordering of the free vertices B: `first` (2018 heuristic sort), `uniform`, `shuffle`, `dfs` (reverse post-order of a DFS of D[B]) |
| `sort_iters`, `sort_iters_per_free`, `sweep` | 12000, 0, 1 | heuristic-sort effort |
| `random_gaps`, `reshuffle_each_gap`, `try_reverse` | 1, 0, 0 | gap order; reshuffle B per gap; also try reverse(B) |
| `free_first` | 0 | emulate 2018 bug B1 (first path vertex treated as free in the opener; values may decrease; the best path seen is kept) |
| `sideways`, `sideways_max` | 0, 1000 | probability of accepting equal-weight openings with a different vertex set (plateau moves; tried, not helpful, off) |
| `max_gaps` | 0 | max gaps sampled per block per opening pass (0 = test all gaps) |
| `local_search`, `rot_max` | `pto` (`auto`: `pto+re`), 2000 | local search of the ILS: `pto` (gap openings), `re` (rotation–extension), `pto+re` (rotation–extension after the gap openings) or `rot` (baseline for symmetric unrooted graphs: Pósa rotations, extensions and insertions of one or two free vertices; stops after `rot_max` rotations without a heavier path) |
| `re_max`, `re_temp`, `re_cool` | 5000 (`auto`: 20000), 0.3 (`auto`: 0.25), 0 | rotation–extension: rotations without a heavier path before it stops; annealing temperature as a multiple of the mean positive arc weight; halve the temperature every `re_max`/4 rotations without a heavier path |
| `re_polish`, `re_cand` | 0 (`auto`: 1), 10 | weighted graphs: segment swaps and 2-opt after rotation–extension; candidate arcs per vertex |
| `lk`, `lk_depth`, `lk_stall`, `lk_seg`, `lk_maxrev` | 0 (`auto`: 1), 50, 1, 50, 0 | iterated Lin–Kernighan on weighted fully symmetric unrooted graphs: moves per chain; kicks without improvement as a multiple of the path length; segment length of a double-bridge kick; skip moves that reverse more path vertices (0: no limit) |
| `ils_keep`, `ils_dfs_steps` | 0.5, 0 | ILS perturbation |
| `init_path` | (none) | ILS: file with a starting path (original vertex ids, whitespace-separated); used if it is a valid path (starting at `--source` if given) better than the DFS start. |
| `ap_init`, `ap_mode` | 0, `off` | ILS assignment opening (`probe`, `auto`, `always`, `off`; preset `auto` uses `probe`, preset `ap_pto` uses `always`, preset `pto_ils` uses `off`) |
| `ap_arc_seconds`, `ap_commit_frac` | 0 (`auto`: 1.1e-5), 0.8 | `ap_mode=probe`: run the auction to the end if `ap_arc_seconds` × arcs ≤ `ap_commit_frac` × `--time` (non-symmetric graphs) |
| `ap_probe_frac`, `ap_sym_frac`, `ap_time_frac` | 0.02, 0.10, 0.40 | `ap_mode=probe`: free probe, limit on symmetric graphs, and soft cap, as fractions of `--time` (`<=0` or `>=1` on `ap_time_frac`: full budget) |
| `ap_sym_threshold`, `ap_skip_min_edges` | 0.90, 50000 | positive-arc symmetry threshold (for `probe` and `auto`) and minimum edge count (for static `ap_mode=auto`) |
| `dfs_first`, `dfs_time_frac` | 0, 0.05 | run initial quick DFS safety net before AP (`auto`: 1), capped at `dfs_time_frac * time` (extended up to $0.25 \cdot T$ if AP is skipped or collapses into symmetric 2-cycles) |
| `escalate_ils`, `ap_restarts` | 0, 0 | multi-scale ILS window schedule + fresh DFS restarts (`auto`: 1), and stagnation-triggered randomized/perturbed-AP + cycle-patching restarts (`auto`: 1) |
| `ils_rounds` | 0 | ILS: stop after this many rounds (0 = only the time limit) |
| `threads` (`--threads`) | 0 | method `ils`: threads (0 = all hardware threads, 1 = sequential) |
| `ls_threads` | 0 | local-search threads, i.e. worker 0 plus helpers (0 = all threads not given to CP-SAT) |
| `share_after`, `share_reset` | -1, 0 | a local-search thread continues from the shared incumbent if heavier: after every round (-1), after k rounds without improvement (k), never (0); whether adopting it restarts the stagnation count |
| `cpsat` | `auto` | `auto` (small graphs, if compiled in; on symmetric ones on probation), `on` (always; error if not compiled in), `off` |
| `cpsat_probation`, `cpsat_probation_ratio` | 0.5, 0.5 | symmetric graphs: at this fraction of `--time`, CP-SAT is stopped if its best path is below this ratio times the best path so far (`cpsat_probation=0`: CP-SAT is not started on symmetric graphs) |
| `cpsat_workers` | 0 | CP-SAT threads (0 = all threads but one, at most 16) |
| `cpsat_max_n`, `cpsat_max_m` | 20000, 100000 | `cpsat=auto`: largest graph handed to CP-SAT |
| `rdfs_steps` | 0 (=10n) | rdfs restart rule |
| `ga_population`, `ga_elite`, `ga_stagnation` | 100, 0.05, 15 | GAMM |

Determinism: with `--threads 1`, `--time 0` and only step-based stopping rules (`dfs_seconds=0 dfs_steps=K pto_seconds=0 pto_passes=K`) a run is a deterministic function of the graph, the options and `--seed` (unit test `WorkBasedRunsAreDeterministic`). Time-based rules make the amount of work machine dependent.

## Output of `lsp solve`

One JSON object: `value`, `num_vertices_path`, `check` (`ok` or the reason the internal checker rejected the path), `work_n`/`work_m` (graph actually searched), `read_seconds`, `preprocess_seconds`, `total_seconds`, counters (`dfs_steps`, `openings`, `open_passes`, `open_improvements`, `dp_vertices`, `sort_ops`, `pto_searches`, `restarts`), all `options`, threads (`threads`, `ls_workers`, `worker_best` and `worker_roles` per local-search thread, `cpsat_available`; if CP-SAT ran: `cpsat_workers`, `cpsat_status`, `cpsat_value`, `cpsat_bound`, `cpsat_solutions`, `cpsat_seconds`, `cpsat_build_seconds`), `trajectory` = list of `[seconds since start of solve, value]` at every improvement, the assignment relaxation (`ap_*` fields, `proven_optimal`), and `path` with `--print-path` (vertex ids of the input file). Exit status 1 if the internal check fails.

`lsp ap GRAPH [--source s] [--path-out FILE]` solves only the relaxation and the patching and prints the bound and the patched path's weight.

`scripts/pathcheck.py` re-checks a path with a pure-Python checker sharing no code with the solver; `scripts/verify_ap_bound.py` recomputes the assignment bound with SciPy.
