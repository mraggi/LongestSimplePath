// The complete heuristic (2018 schedule and variants), baselines and the option set used for ablations.
#pragma once

#include "lsp/ap.hpp"
#include "lsp/cpsat.hpp"
#include "lsp/dfs.hpp"
#include "lsp/pto.hpp"

#include <map>

namespace lsp {

enum class PtoMode
{
    Open,     // edge opening (paper §3.2.4-3.2.5)
    Reimpose, // only impose the path on fresh random PTOs (paper §3.2.1)
};

struct SolverOptions
{
    // A default-constructed SolverOptions is the adaptive general-purpose method (preset "auto") with
    // a time limit of kDefaultTimeLimit seconds. The member initializers below are the values of preset
    // "pto_contest" (the 2016-2018 code, whose schedule was tuned for a 1-second contest run); every
    // preset starts from them (apply_preset).
    SolverOptions();
    static constexpr double kDefaultTimeLimit = 10;

    std::string method = "classic"; // classic | ils | rdfs | greedy | gamm
    double time_limit = 0;           // seconds (0 = no limit); kDefaultTimeLimit when default-constructed
    std::uint64_t seed = 1;
    Vertex source = kNoVertex;       // rooted variant: paths must start here
    int threads = 0;                 // method ils: threads of the parallel portfolio (0: all hardware threads; 1: sequential)
    bool largest_wcc_only = true;    // 2018 keeps only the largest weakly connected component

    // vertex orders / DFS guidance
    OrderingOptions ordering;
    int param_restarts = 10;                 // number of parameter sets (outer loop of 2018)
    std::string params = "2018";             // 2018 | fixed (always P0) | random
    // DFS
    int fwd_starts = 5;
    int bwd_starts = 3;
    int erase = 16;                          // vertices erased before searching in the other direction
    bool backward = true;                    // run dfs_backward_full
    bool other_direction = true;             // erase-and-extend in the other direction
    bool ranked_starts = true;               // alternate ranked and random starts (else random only)
    bool faithful_backward_greedy = true;    // 2018 extends the back greedily before a backward search
    StopRule dfs_stop{0.1, 0};
    // PTO
    bool pto = true;
    bool pto_each_dfs = true;
    PtoMode pto_mode = PtoMode::Open;
    StopRule pto_stop{4.0, 0};               // seconds / passes without improvement
    bool pto_incremental = true;
    OpenerOptions opener;
    std::int64_t sideways_max = 1000;        // plateau moves without improvement before a PTO search stops
    std::string local_search = "pto";      // ils: pto (gap openings) | rot (baseline: Posa rotations, extensions and
                                             //   insertions of one or two free vertices; symmetric unrooted graphs only)
    std::int64_t rot_max = 2000;             // rot: rotations without improvement before the local search stops
                                             // re: rotation-extension (directed rotations, Posa rotations on symmetric
                                             //   graphs, extensions, insertions; any digraph); pto+re: re after pto
    std::int64_t re_max = 5000;              // re: rotations without a heavier path before the local search stops
    double re_temp = 0.3;                    // re: a rotation losing d is accepted w.p. exp(-d / (re_temp * mean arc weight))
    bool re_cool = false;                    // re: the temperature halves every re_max / 4 rotations without a heavier path
    bool re_polish = false;                  // pto+re, weighted graphs: arc-exchange polish (segment swaps; 2-opt if symmetric)
    std::int64_t re_cand = 10;               // re_polish: candidate arcs per vertex (the heaviest out- and in-arcs)
    // 2026-12-08: Lin-Kernighan with kicks (iterated LK) after rotation-extension, on weighted fully symmetric unrooted
    // graphs (a travelling-salesman problem on the path's vertices plus a dummy vertex); stops after lk_stall times
    // the path length kicks without a heavier path
    bool lk = false;
    std::int64_t lk_depth = 50;              // lk: moves per Lin-Kernighan chain
    double lk_stall = 1;                     // lk: kicks without improvement, as a multiple of the path length
    std::int64_t lk_seg = 50;                // lk: the two segments of a kick (double bridge) have 1..lk_seg vertices
    std::int64_t lk_maxrev = 0;              // lk: skip moves that reverse more than this many path vertices (0: no limit)

    // ILS (modern schedule) and adaptive AP/DFS scheduling: see solver.cpp
    double ils_keep_fraction = 0.5;          // fraction of the path kept when perturbing
    std::int64_t ils_dfs_steps = 0;          // 0: use dfs_stop
    std::int64_t ils_rounds = 0;             // stop after this many ILS rounds (0: only the time limit); for deterministic runs
    std::string init_path;                   // ils: file with a starting path (original vertex ids); used if better than the DFS start
    bool ap_init = false;                    // ils: enable the assignment-relaxation opening (governed by ap_mode)
    std::string ap_mode = "off";             // off | probe | auto | always ("probe" uses online timed probe + velocity extrapolation)
    double ap_probe_frac = 0.02;             // probe mode: initial free probe fraction of time_limit (e.g. 2%)
    double ap_sym_frac = 0.10;               // probe mode: on symmetric graphs, the auction must finish within this fraction
    double ap_arc_seconds = 0;               // probe mode: pessimistic auction time per arc (0: never commit; auto: 1.1e-5,
                                             // the slowest per-arc time on the main benchmark on the authors' machine)
    double ap_commit_frac = 0.8;             // probe mode, non-symmetric graph: run the auction to the end (as ap_pto) if
                                             // ap_arc_seconds * arcs <= ap_commit_frac * T
    double ap_time_frac = 1.0;               // max fraction of time_limit allotted to solve_ap (<=0 or >=1: full time_limit)
    double ap_sym_threshold = 0.90;          // probe/auto mode: symmetry ratio >= this marks graph as symmetric 2-cycle regime
    std::size_t ap_skip_min_edges = 50000;   // auto mode (static): below this edge count AP takes milliseconds, so run it anyway
    bool dfs_first = false;                  // ils: run initial DFS construction before AP so an incumbent exists immediately
    double dfs_time_frac = 0.05;             // max fraction of time_limit allotted to initial DFS when dfs_first is true
    bool escalate_ils = false;               // ils: vary perturbation keep-fraction and fresh restarts when stagnant
    bool ap_restarts = false;                // ils: run perturbed-weight AP+patching escapes when stagnant and AP is fast

    // parallel solve (method ils, threads > 1): worker 0 runs the sequential schedule above; helpers join once its first
    // local search has ended and run more ILS rounds from the shared incumbent with other seeds; CP-SAT (if compiled in)
    // runs alongside on small directed graphs. All share the incumbent.
    int ls_threads = 0;                      // local-search threads: worker 0 + helpers (0: all threads not given to CP-SAT)
    int share_after = -1;                    // a worker continues from the shared incumbent if it is heavier: after this many
                                             // rounds without improvement (-1: after every round; 0: never)
    bool share_reset = false;                // adopting the shared incumbent counts as an improvement (restarts the escalation)
    bool helper = false;                     // internal: this worker is a helper
    std::string cpsat = "auto";              // auto | on | off
    int cpsat_workers = 0;                   // CP-SAT threads (0: all but one, at most 16; its large-neighbourhood
                                             // workers need them, and the local search keeps one thread)
    Vertex cpsat_max_n = 20000;              // cpsat=auto: only graphs with at most this many vertices,
    std::size_t cpsat_max_m = 100000;        //   at most this many arcs
    double cpsat_probation = 0.5;            // symmetric graphs (rho >= ap_sym_threshold): CP-SAT runs on probation; at this
                                             //   fraction of T it is stopped (its threads become helpers) if its best path is
    double cpsat_probation_ratio = 0.5;      //   below this ratio times the incumbent; cpsat_probation = 0: no CP-SAT there

    // baselines
    std::int64_t rdfs_steps = 0;             // restart after this many steps w/o improvement (0: 10*n)
    int ga_population = 100;                 // GAMM (Portugal et al. 2010)
    double ga_elite = 0.05;
    int ga_stagnation = 15;                  // generations without improvement before restarting

    // Presets: "auto" (the default: assignment opening and PTO-ILS scheduled by runtime probes and
    // stagnation feedback), "ap_pto" (always solves the assignment relaxation first, then PTO-ILS),
    // "pto_ils" (anytime ILS, DFS post-order ordering of B, symmetric orders, work-based stopping
    // rules, no restriction to the largest weak component; no assignment relaxation) and
    // "pto_contest" (faithful to the 2016-2018 code: a fixed schedule with 0.1 s / 4 s stagnation
    // timers and 10 parameter sets, tuned for the 1-second Oracle MDC 2015 contest run; the timers do
    // not grow with time_limit). A preset resets the algorithmic options and keeps time_limit, seed
    // and source (and threads).
    void apply_preset(const std::string& name);
    // Applies "key=value"; throws on unknown keys.
    void set(const std::string& key, const std::string& value);
    [[nodiscard]] std::map<std::string, std::string> describe() const;

private:
    struct Base2018
    {
    };
    explicit SolverOptions(Base2018) {} // the member initializers: preset "pto_contest"
};

struct TrajectoryPoint
{
    double time;
    Weight value;
};

// The assignment-relaxation opening (ap_init); see ap.hpp.
struct ApReport
{
    bool ran = false;
    bool skipped = false;           // true when AP was skipped or bailed out after probe
    bool committed = false;         // probe mode: the graph was small enough for the time limit to run the auction to the end
    bool solved = false;            // false if the deadline expired during the auction
    int restarts = 0;               // perturbed-AP multistart solves completed during ILS
    int restart_improvements = 0;   // times a perturbed-AP restart improved the global incumbent
    bool certified = false;         // dual check of the AP optimum passed
    bool bound_global = false;      // the searched graph is the whole problem (no largest-WCC restriction)
    Weight bound = 0;               // AP optimum: upper bound on every simple path of the searched graph
    std::size_t path_vertices = 0;  // vertices on the AP path
    std::size_t cycles = 0;         // AP cycles of length >= 2
    std::size_t cycle_vertices = 0;
    Weight patched = 0;             // value of the patched path
    double ap_seconds = 0;
    double patch_seconds = 0;
    std::int64_t bids = 0;
    int phases = 0;
    PatchStats patch;
};

struct SolveResult
{
    Path best;                      // in the numbering of the input digraph
    std::vector<TrajectoryPoint> trajectory; // (time since start of solve, value) at every improvement
    double preprocess_seconds = 0;
    double total_seconds = 0;
    DfsStats dfs;
    OpenStats open;
    std::int64_t pto_searches = 0;
    std::int64_t restarts = 0;
    std::int64_t lk_kicks = 0;        // lk_search: kicks (double bridges) tried
    std::int64_t lk_improvements = 0; // lk_search: kicks that led to a heavier tour
    Vertex work_vertices = 0;       // vertices of the graph actually searched
    std::size_t work_edges = 0;
    double sym_ratio = 0;           // fraction of positive-weight arcs u->v with matching v->u of equal weight
    bool has_negative = false;      // whether the searched graph has any negative-weight arc
    ApReport ap;
    bool proven_optimal = false;    // the best path reached a certified bound (AP or CP-SAT) of the whole problem
    int threads = 1;                // threads used (portfolio workers + CP-SAT threads)
    int ls_workers = 1;             // local-search workers
    std::vector<Weight> worker_best; // best path value found by each local-search worker
    std::vector<std::string> worker_roles;
    CpsatResult cpsat;              // cpsat.status empty: CP-SAT did not run
    int cpsat_workers = 0;
    bool cpsat_dismissed = false;   // CP-SAT ran on probation and was stopped; its threads became helpers
};

// opt.threads resolved: 0 means all hardware threads
[[nodiscard]] int resolved_threads(const SolverOptions& opt);

SolveResult solve(const Digraph& g, const SolverOptions& opt);

} // namespace lsp
