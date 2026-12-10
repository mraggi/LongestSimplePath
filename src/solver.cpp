#include "lsp/solver.hpp"

#include <atomic>
#include <cmath>
#include <deque>
#include <exception>
#include <fstream>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace lsp {

// ---------------------------------------------------------------- options

namespace {

bool parse_bool(const std::string& v)
{
    if (v == "1" || v == "true" || v == "on" || v == "yes")
        return true;
    if (v == "0" || v == "false" || v == "off" || v == "no")
        return false;
    throw std::invalid_argument("bad boolean: " + v);
}

ScoreRule parse_score(const std::string& v)
{
    if (v == "low")
        return ScoreRule::Low;
    if (v == "high")
        return ScoreRule::High;
    if (v == "random")
        return ScoreRule::Random;
    if (v == "none")
        return ScoreRule::None;
    throw std::invalid_argument("bad score rule: " + v);
}

std::string score_name(ScoreRule r)
{
    switch (r)
    {
    case ScoreRule::Low:
        return "low";
    case ScoreRule::High:
        return "high";
    case ScoreRule::Random:
        return "random";
    case ScoreRule::None:
        return "none";
    }
    return "?";
}

BOrderRule parse_border(const std::string& v)
{
    if (v == "first")
        return BOrderRule::HeuristicFirst;
    if (v == "uniform")
        return BOrderRule::HeuristicUniform;
    if (v == "shuffle")
        return BOrderRule::ShuffleOnly;
    if (v == "dfs")
        return BOrderRule::DfsPostorder;
    throw std::invalid_argument("bad B-order rule: " + v);
}

std::string border_name(BOrderRule r)
{
    switch (r)
    {
    case BOrderRule::HeuristicFirst:
        return "first";
    case BOrderRule::HeuristicUniform:
        return "uniform";
    case BOrderRule::ShuffleOnly:
        return "shuffle";
    case BOrderRule::DfsPostorder:
        return "dfs";
    }
    return "?";
}

template <class T>
std::string str(const T& x)
{
    std::ostringstream ss;
    ss << x;
    return ss.str();
}

} // namespace

SolverOptions::SolverOptions() : SolverOptions(Base2018{})
{
    apply_preset("auto");
    time_limit = kDefaultTimeLimit;
}

void SolverOptions::apply_preset(const std::string& name)
{
    if (name != "pto_contest" && name != "pto_ils" && name != "ap_pto" && name != "auto")
        throw std::invalid_argument("unknown preset: " + name + " (presets: auto, ap_pto, pto_ils, pto_contest)");
    // a preset resets the algorithmic options but keeps the run parameters
    const double t = time_limit;
    const std::uint64_t s = seed;
    const Vertex src = source;
    const int th = threads;
    *this = SolverOptions(Base2018{});
    time_limit = t;
    seed = s;
    source = src;
    threads = th;
    if (name == "pto_contest")
        return;
    method = "ils";
    largest_wcc_only = false;
    ordering.symmetric_in = true;
    ordering.in_score_typo = false;
    ordering.heavy_arcs_first = true; // weighted graphs: try heavier arcs first (no effect with unit weights)
    faithful_backward_greedy = false;
    dfs_stop = {0, 100000};
    pto_stop = {0, 3};
    opener.border = BOrderRule::DfsPostorder;
    opener.skip_block_size = 1; // open every non-trivial SCC (needed for the certificates)
    opener.min_free = 1;
    if (name == "pto_ils")
    {
        ap_init = false;
        ap_mode = "off";
        return;
    }
    if (name == "ap_pto")
    {
        // Fixed specialist AP-PTO (always runs exact AP first, then fixed ILS)
        ap_init = true;
        ap_mode = "always";
        ap_time_frac = 1.0;
        dfs_first = false;
        escalate_ils = false;
        ap_restarts = false;
        return;
    }
    // name == "auto": probe- and stagnation-driven general-purpose default
    dfs_first = true;
    dfs_time_frac = 0.05;
    ap_init = true;
    ap_mode = "probe";
    ap_probe_frac = 0.02;
    ap_sym_frac = 0.10;
    ap_arc_seconds = 1.1e-5;
    ap_commit_frac = 0.8;
    ap_time_frac = 0.40;
    ap_sym_threshold = 0.90;
    escalate_ils = true;
    ap_restarts = true;
    // 2026-12-07: after each local search by gap openings, rotation-extension (re_search). It fixes the coverage gap on
    // random graphs with many opposite arcs (LKH-3 and CP-SAT were up to 13% ahead); temperature and patience chosen on
    // the tuning graphs cyct_* (results/re_tune*), checked on the main, rooted and large graphs (results/re_*)
    local_search = "pto+re";
    re_temp = 0.25;
    re_max = 20000;
    re_polish = true; // weighted graphs: segment swaps and 2-opt after rotation-extension (results/re_tune4)
    // 2026-12-08: weighted, fully symmetric graphs: Lin-Kernighan with kicks after rotation-extension (LKH-3 was up to
    // 2.3% ahead of 8-thread auto on cyc_sym16/32/64_w); stall limit chosen on the tuning graphs (results/lk_tune*)
    lk = true;
    lk_stall = 1;
}

void SolverOptions::set(const std::string& key, const std::string& value)
{
    auto d = [&] { return std::stod(value); };
    auto i64 = [&] { return std::stoll(value); };
    auto b = [&] { return parse_bool(value); };
    if (key == "preset")
        apply_preset(value);
    else if (key == "method")
        method = value;
    else if (key == "time")
        time_limit = d();
    else if (key == "seed")
        seed = std::stoull(value);
    else if (key == "source")
        source = static_cast<Vertex>(i64());
    else if (key == "largest_wcc")
        largest_wcc_only = b();
    else if (key == "rank")
        ordering.use_rank = b();
    else if (key == "degree_rules")
        ordering.use_degree_rules = b();
    else if (key == "score")
        ordering.score = parse_score(value);
    else if (key == "symmetric_in")
        ordering.symmetric_in = b();
    else if (key == "in_score_typo")
        ordering.in_score_typo = b();
    else if (key == "weighted_scores")
        ordering.weighted_scores = b();
    else if (key == "heavy_first")
        ordering.heavy_arcs_first = b();
    else if (key == "param_restarts")
        param_restarts = static_cast<int>(i64());
    else if (key == "params")
        params = value;
    else if (key == "fwd_starts")
        fwd_starts = static_cast<int>(i64());
    else if (key == "bwd_starts")
        bwd_starts = static_cast<int>(i64());
    else if (key == "erase")
        erase = static_cast<int>(i64());
    else if (key == "backward")
        backward = b();
    else if (key == "other_direction")
        other_direction = b();
    else if (key == "ranked_starts")
        ranked_starts = b();
    else if (key == "faithful_backward_greedy")
        faithful_backward_greedy = b();
    else if (key == "dfs_seconds")
        dfs_stop.seconds_without_improvement = d();
    else if (key == "dfs_steps")
        dfs_stop.steps_without_improvement = i64();
    else if (key == "pto")
        pto = b();
    else if (key == "local_search" || key == "ls")
    {
        if (value != "pto" && value != "rot" && value != "re" && value != "pto+re")
            throw std::invalid_argument("bad local_search (expected pto|rot|re|pto+re): " + value);
        local_search = value;
    }
    else if (key == "rot_max")
        rot_max = i64();
    else if (key == "re_max")
        re_max = i64();
    else if (key == "re_temp")
        re_temp = d();
    else if (key == "re_cool")
        re_cool = b();
    else if (key == "re_polish")
        re_polish = b();
    else if (key == "re_cand")
        re_cand = i64();
    else if (key == "lk")
        lk = b();
    else if (key == "lk_depth")
        lk_depth = i64();
    else if (key == "lk_stall")
        lk_stall = d();
    else if (key == "lk_seg")
        lk_seg = i64();
    else if (key == "lk_maxrev")
        lk_maxrev = i64();
    else if (key == "pto_each_dfs")
        pto_each_dfs = b();
    else if (key == "pto_mode")
    {
        if (value == "open")
            pto_mode = PtoMode::Open;
        else if (value == "reimpose")
            pto_mode = PtoMode::Reimpose;
        else
            throw std::invalid_argument("bad pto_mode: " + value);
    }
    else if (key == "pto_seconds")
        pto_stop.seconds_without_improvement = d();
    else if (key == "pto_passes")
        pto_stop.steps_without_improvement = i64();
    else if (key == "pto_incremental")
        pto_incremental = b();

    else if (key == "skip_block")
        opener.skip_block_size = static_cast<std::int32_t>(i64());
    else if (key == "min_free")
        opener.min_free = static_cast<std::int32_t>(i64());
    else if (key == "border")
        opener.border = parse_border(value);
    else if (key == "sort_iters")
        opener.sort_iters = i64();
    else if (key == "sort_iters_per_free")
        opener.sort_iters_per_free = d();
    else if (key == "sweep")
        opener.sweep = b();
    else if (key == "random_gaps")
        opener.random_gap_order = b();
    else if (key == "reshuffle_each_gap")
        opener.reshuffle_each_gap = b();
    else if (key == "try_reverse")
        opener.try_reverse = b();
    else if (key == "free_first")
        opener.free_first = b();
    else if (key == "sideways")
        opener.sideways = d();
    else if (key == "max_gaps")
        opener.max_gaps = static_cast<std::int32_t>(i64());
    else if (key == "sideways_max")
        sideways_max = i64();
    else if (key == "ils_keep")
        ils_keep_fraction = d();
    else if (key == "ils_dfs_steps")
        ils_dfs_steps = i64();
    else if (key == "ils_rounds")
        ils_rounds = i64();
    else if (key == "init_path")
        init_path = value;
    else if (key == "ap_init")
    {
        ap_init = b();
        ap_mode = ap_init ? (ap_mode == "off" ? "always" : ap_mode) : "off";
    }
    else if (key == "ap_mode" || key == "ap")
    {
        if (value == "off" || value == "0" || value == "false" || value == "no")
        {
            ap_init = false;
            ap_mode = "off";
        }
        else if (value == "probe" || value == "auto")
        {
            ap_init = true;
            ap_mode = value;
        }
        else if (value == "always" || value == "on" || value == "1" || value == "true" || value == "yes")
        {
            ap_init = true;
            ap_mode = "always";
        }
        else
            throw std::invalid_argument("bad ap_mode (expected probe|auto|always|off): " + value);
    }
    else if (key == "ap_probe_frac")
        ap_probe_frac = d();
    else if (key == "ap_sym_frac")
        ap_sym_frac = d();
    else if (key == "ap_arc_seconds")
        ap_arc_seconds = d();
    else if (key == "ap_commit_frac")
        ap_commit_frac = d();
    else if (key == "ap_time_frac")
        ap_time_frac = d();
    else if (key == "ap_sym_threshold")
        ap_sym_threshold = d();
    else if (key == "ap_skip_min_edges")
        ap_skip_min_edges = static_cast<std::size_t>(i64());
    else if (key == "dfs_first")
        dfs_first = b();
    else if (key == "dfs_time_frac")
        dfs_time_frac = d();
    else if (key == "escalate_ils")
        escalate_ils = b();
    else if (key == "ap_restarts")
        ap_restarts = b();
    else if (key == "rdfs_steps")
        rdfs_steps = i64();
    else if (key == "ga_population")
        ga_population = static_cast<int>(i64());
    else if (key == "ga_elite")
        ga_elite = d();
    else if (key == "ga_stagnation")
        ga_stagnation = static_cast<int>(i64());
    else if (key == "threads")
        threads = static_cast<int>(i64());
    else if (key == "share_after")
        share_after = static_cast<int>(i64());
    else if (key == "share_reset")
        share_reset = b();
    else if (key == "ls_threads")
        ls_threads = static_cast<int>(i64());
    else if (key == "cpsat")
    {
        if (value != "auto" && value != "on" && value != "off")
            throw std::invalid_argument("cpsat must be auto, on or off");
        cpsat = value;
    }
    else if (key == "cpsat_workers")
        cpsat_workers = static_cast<int>(i64());
    else if (key == "cpsat_max_n")
        cpsat_max_n = static_cast<Vertex>(i64());
    else if (key == "cpsat_max_m")
        cpsat_max_m = static_cast<std::size_t>(i64());
    else if (key == "cpsat_probation")
        cpsat_probation = d();
    else if (key == "cpsat_probation_ratio")
        cpsat_probation_ratio = d();
    else
        throw std::invalid_argument("unknown option: " + key);
}

std::map<std::string, std::string> SolverOptions::describe() const
{
    std::map<std::string, std::string> m;
    m["method"] = method;
    m["time"] = str(time_limit);
    m["seed"] = str(seed);
    m["source"] = str(source);
    m["largest_wcc"] = str(largest_wcc_only);
    m["rank"] = str(ordering.use_rank);
    m["degree_rules"] = str(ordering.use_degree_rules);
    m["score"] = score_name(ordering.score);
    m["symmetric_in"] = str(ordering.symmetric_in);
    m["in_score_typo"] = str(ordering.in_score_typo);
    m["weighted_scores"] = str(ordering.weighted_scores);
    m["heavy_first"] = str(ordering.heavy_arcs_first);
    m["param_restarts"] = str(param_restarts);
    m["params"] = params;
    m["fwd_starts"] = str(fwd_starts);
    m["bwd_starts"] = str(bwd_starts);
    m["erase"] = str(erase);
    m["backward"] = str(backward);
    m["other_direction"] = str(other_direction);
    m["ranked_starts"] = str(ranked_starts);
    m["faithful_backward_greedy"] = str(faithful_backward_greedy);
    m["dfs_seconds"] = str(dfs_stop.seconds_without_improvement);
    m["dfs_steps"] = str(dfs_stop.steps_without_improvement);
    m["pto"] = str(pto);
    m["pto_each_dfs"] = str(pto_each_dfs);
    m["local_search"] = local_search;
    m["rot_max"] = str(rot_max);
    m["re_max"] = str(re_max);
    m["re_temp"] = str(re_temp);
    m["re_cool"] = str(re_cool);
    m["re_polish"] = str(re_polish);
    m["re_cand"] = str(re_cand);
    m["lk"] = str(lk);
    m["lk_depth"] = str(lk_depth);
    m["lk_stall"] = str(lk_stall);
    m["lk_seg"] = str(lk_seg);
    m["lk_maxrev"] = str(lk_maxrev);
    m["pto_mode"] = pto_mode == PtoMode::Open ? "open" : "reimpose";
    m["pto_seconds"] = str(pto_stop.seconds_without_improvement);
    m["pto_passes"] = str(pto_stop.steps_without_improvement);
    m["pto_incremental"] = str(pto_incremental);
    m["skip_block"] = str(opener.skip_block_size);
    m["min_free"] = str(opener.min_free);
    m["border"] = border_name(opener.border);
    m["sort_iters"] = str(opener.sort_iters);
    m["sort_iters_per_free"] = str(opener.sort_iters_per_free);
    m["sweep"] = str(opener.sweep);
    m["random_gaps"] = str(opener.random_gap_order);
    m["reshuffle_each_gap"] = str(opener.reshuffle_each_gap);
    m["try_reverse"] = str(opener.try_reverse);
    m["free_first"] = str(opener.free_first);
    m["sideways"] = str(opener.sideways);
    m["max_gaps"] = str(opener.max_gaps);
    m["sideways_max"] = str(sideways_max);
    m["ils_keep"] = str(ils_keep_fraction);
    m["ils_dfs_steps"] = str(ils_dfs_steps);
    m["ils_rounds"] = str(ils_rounds);
    if (!init_path.empty())
        m["init_path"] = init_path;
    m["ap_init"] = str(ap_init);
    m["ap_mode"] = ap_mode;
    m["ap_probe_frac"] = str(ap_probe_frac);
    m["ap_sym_frac"] = str(ap_sym_frac);
    m["ap_arc_seconds"] = str(ap_arc_seconds);
    m["ap_commit_frac"] = str(ap_commit_frac);
    m["ap_time_frac"] = str(ap_time_frac);
    m["ap_sym_threshold"] = str(ap_sym_threshold);
    m["ap_skip_min_edges"] = str(ap_skip_min_edges);
    m["dfs_first"] = str(dfs_first);
    m["dfs_time_frac"] = str(dfs_time_frac);
    m["escalate_ils"] = str(escalate_ils);
    m["ap_restarts"] = str(ap_restarts);
    m["rdfs_steps"] = str(rdfs_steps);
    m["ga_population"] = str(ga_population);
    m["ga_elite"] = str(ga_elite);
    m["ga_stagnation"] = str(ga_stagnation);
    m["threads"] = str(threads);
    m["share_after"] = str(share_after);
    m["share_reset"] = str(share_reset);
    m["ls_threads"] = str(ls_threads);
    m["cpsat"] = cpsat;
    m["cpsat_workers"] = str(cpsat_workers);
    m["cpsat_max_n"] = str(cpsat_max_n);
    m["cpsat_max_m"] = str(cpsat_max_m);
    m["cpsat_probation"] = str(cpsat_probation);
    m["cpsat_probation_ratio"] = str(cpsat_probation_ratio);
    return m;
}

// ---------------------------------------------------------------- solver

namespace {

// The searched digraph (largest weak component, or the part reachable from the source without arcs into it),
// shared read-only by all workers of a parallel solve.
struct Prepared
{
    Digraph g;
    std::vector<Vertex> old_of_new;
    Vertex source = kNoVertex;
    bool bound_global = false; // a bound on g bounds the whole problem
    SccInfo scc;
    double sym_ratio = 0;      // fraction of positive-weight arcs u->v with a matching v->u of equal weight
    bool has_negative = false;
};

Prepared prepare(const Digraph& input, const SolverOptions& opt)
{
    Prepared P;
    const Vertex n = input.num_vertices();
    std::vector<char> keep(static_cast<std::size_t>(n), 1);
    if (opt.source != kNoVertex)
    {
        if (opt.source < 0 || opt.source >= n)
            throw std::invalid_argument("source out of range");
        keep = reachable_from(input, opt.source);
    }
    else if (opt.largest_wcc_only && n > 0)
    {
        std::int32_t cnt = 0;
        auto w = weak_components(input, cnt);
        std::vector<std::int32_t> sz(static_cast<std::size_t>(cnt), 0);
        for (auto c : w)
            ++sz[static_cast<std::size_t>(c)];
        const auto big = static_cast<std::int32_t>(std::ranges::max_element(sz) - sz.begin());
        for (Vertex v = 0; v < n; ++v)
            keep[static_cast<std::size_t>(v)] = static_cast<char>(w[static_cast<std::size_t>(v)] == big);
    }
    P.g = input.induced(keep, P.old_of_new);
    if (opt.source != kNoVertex)
    {
        for (Vertex v = 0; v < P.g.num_vertices(); ++v)
            if (P.old_of_new[static_cast<std::size_t>(v)] == opt.source)
                P.source = v;
        P.g = P.g.without_in_arcs(P.source);
    }
    // a bound on g_ bounds the whole problem unless vertices were dropped for another reason
    // than unreachability from the source
    P.bound_global = opt.source != kNoVertex || P.g.num_vertices() == n;
    P.scc = compute_scc(P.g);
    // Measure positive-arc symmetry and presence of negative weights in O(m) via two-pointer scan
    std::size_t pos_arcs = 0;
    std::size_t sym_pos_arcs = 0;
    P.has_negative = false;
    for (Vertex u = 0; u < P.g.num_vertices(); ++u)
    {
        const auto oa = P.g.out(u);
        const auto ia = P.g.in(u);
        std::size_t j = 0;
        for (const auto& a : oa)
        {
            if (a.w < 0)
                P.has_negative = true;
            if (a.w > 0)
            {
                ++pos_arcs;
                while (j < ia.size() && ia[j].v < a.v)
                    ++j;
                if (j < ia.size() && ia[j].v == a.v && ia[j].w == a.w)
                    ++sym_pos_arcs;
            }
        }
    }
    P.sym_ratio = pos_arcs > 0 ? static_cast<double>(sym_pos_arcs) / static_cast<double>(pos_arcs) : 0.0;
    return P;
}

// symmetric graph without negative weights: the assignment optimum is a soup of 2-cycles
bool symmetric_trap(const Prepared& P, const SolverOptions& opt)
{
    return P.source == kNoVertex && !P.has_negative && P.sym_ratio >= opt.ap_sym_threshold;
}

// The incumbent shared by the workers of a parallel solve (paths in the numbering of Prepared::g).
struct Shared
{
    explicit Shared(Stopwatch c) : clock(c) {}
    Stopwatch clock;
    std::mutex mu;
    std::vector<Vertex> best;                // guarded by mu
    Weight best_value = kNegInf;             // guarded by mu
    std::vector<TrajectoryPoint> trajectory; // guarded by mu
    std::atomic<Weight> recorded{kNegInf};
    std::atomic<Weight> value{kNegInf};      // weight of `best`
    std::atomic<Weight> bound{std::numeric_limits<Weight>::max()};
    std::atomic<bool> stop{false};           // the incumbent reached a certified bound
    std::atomic<bool> ready{false};          // worker 0 has finished its first local search: helpers may start

    void record(Weight v)
    {
        if (v <= recorded.load(std::memory_order_relaxed))
            return;
        const std::lock_guard lk(mu);
        if (v > recorded.load(std::memory_order_relaxed))
        {
            recorded.store(v);
            trajectory.push_back({clock.seconds(), v});
        }
    }
    void offer(const std::vector<Vertex>& p, Weight v)
    {
        if (p.empty())
            return;
        if (v > value.load(std::memory_order_relaxed))
        {
            const std::lock_guard lk(mu);
            if (v > best_value)
            {
                best = p;
                best_value = v;
                value.store(v);
            }
        }
        record(v);
        check();
    }
    void set_bound(Weight b)
    {
        Weight cur = bound.load();
        while (b < cur && !bound.compare_exchange_weak(cur, b))
        {
        }
        check();
    }
    void check()
    {
        if (value.load() >= bound.load())
            stop.store(true);
    }
    std::vector<Vertex> get()
    {
        const std::lock_guard lk(mu);
        return best;
    }
};

class Solver
{
public:
    // sequential solve
    Solver(const Digraph& input, const SolverOptions& opt)
        : opt_(opt), rng_(opt.seed), deadline_(Deadline::in(opt.time_limit)),
          prep_(std::make_shared<const Prepared>(prepare(input, opt))), g_(prep_->g), old_of_new_(prep_->old_of_new),
          source_(prep_->source), scc_(prep_->scc), sym_ratio_(prep_->sym_ratio), has_negative_(prep_->has_negative),
          bound_global_(prep_->bound_global)
    {
        init_report();
    }
    // one worker of a parallel solve: shared graph, clock, deadline and incumbent
    Solver(std::shared_ptr<const Prepared> prep, const SolverOptions& opt, Shared* sh, Stopwatch clock, Deadline dl)
        : opt_(opt), rng_(opt.seed), clock_(clock), deadline_(dl), prep_(std::move(prep)), sh_(sh), g_(prep_->g),
          old_of_new_(prep_->old_of_new), source_(prep_->source), scc_(prep_->scc), sym_ratio_(prep_->sym_ratio),
          has_negative_(prep_->has_negative), bound_global_(prep_->bound_global)
    {
        init_report();
    }

private:
    void init_report()
    {
        res_.preprocess_seconds = clock_.seconds();
        res_.work_vertices = g_.num_vertices();
        res_.work_edges = g_.num_edges();
        res_.sym_ratio = sym_ratio_;
        res_.has_negative = has_negative_;
    }

public:
    SolveResult run()
    {
        if (g_.num_vertices() > 0)
        {
            // the trivial path is always available
            offer({source_ != kNoVertex ? source_ : 0}, 0);
            if (opt_.method == "classic")
                classic();
            else if (opt_.method == "ils" && opt_.helper && sh_ != nullptr)
                helper_ils();
            else if (opt_.method == "ils")
                ils();
            else if (opt_.method == "rdfs")
                rdfs();
            else if (opt_.method == "greedy")
                greedy();
            else if (opt_.method == "gamm")
                gamm();
            else
                throw std::invalid_argument("unknown method: " + opt_.method);
        }
        res_.best.vertices.clear();
        for (Vertex v : best_)
            res_.best.vertices.push_back(old_of_new_[static_cast<std::size_t>(v)]);
        res_.best.value = best_value_;
        res_.proven_optimal = proven_optimal();
        res_.total_seconds = clock_.seconds();
        return std::move(res_);
    }

private:
    // ---- incumbent
    void record(Weight v)
    {
        if (v > best_value_)
        {
            best_value_ = v;
            res_.trajectory.push_back({clock_.seconds(), v});
        }
        if (sh_ != nullptr)
            sh_->record(v);
    }
    void offer(const std::vector<Vertex>& p, Weight v)
    {
        if (p.empty())
            return;
        if (v > best_path_value_)
        {
            best_ = p;
            best_path_value_ = v;
        }
        if (sh_ != nullptr)
            sh_->offer(p, v);
        record(v);
    }
    ValueSink sink()
    {
        return [this](Weight v) { record(v); };
    }
    Weight path_value(const std::vector<Vertex>& p) const
    {
        Weight s = 0;
        for (std::size_t i = 1; i < p.size(); ++i)
            s += *g_.arc_weight(p[i - 1], p[i]);
        return s;
    }

    // ---- DFS building blocks (2018 dfs_search_path_forward/backward)
    std::vector<Vertex> dfs_forward(const SearchOrders& so, std::vector<Vertex> start, StopRule stop, const Deadline& dl)
    {
        InPlaceDfs d(g_.num_vertices(), so.out_adj);
        d.reset(start);
        d.greedy_extend();
        auto p = d.run(stop, dl, res_.dfs, sink());
        offer(p, path_value(p));
        return p;
    }
    std::vector<Vertex> dfs_forward(const SearchOrders& so, std::vector<Vertex> start, StopRule stop)
    {
        return dfs_forward(so, std::move(start), stop, deadline_);
    }
    std::vector<Vertex> dfs_backward(const SearchOrders& so, std::vector<Vertex> start, StopRule stop, const Deadline& dl)
    {
        if (opt_.faithful_backward_greedy)
        {
            // 2018: ExpandGreedyBack before the backward enumeration
            InPlaceDfs f(g_.num_vertices(), so.out_adj);
            f.reset(start);
            f.greedy_extend();
            start = f.sequence();
        }
        InPlaceDfs d(g_.num_vertices(), so.in_adj);
        d.reset(reversed(std::move(start)));
        d.greedy_extend();
        auto p = reversed(d.run(stop, dl, res_.dfs, sink()));
        offer(p, path_value(p));
        return p;
    }
    std::vector<Vertex> dfs_backward(const SearchOrders& so, std::vector<Vertex> start, StopRule stop)
    {
        return dfs_backward(so, std::move(start), stop, deadline_);
    }

    Vertex random_vertex() { return static_cast<Vertex>(rng_.below(static_cast<std::uint64_t>(g_.num_vertices()))); }

    std::vector<Vertex> dfs_forward_full(const SearchOrders& so, const Deadline& dl)
    {
        if (source_ != kNoVertex)
        {
            auto p = dfs_forward(so, {source_}, opt_.dfs_stop, dl);
            offer(p, path_value(p));
            return p;
        }
        std::vector<Vertex> best;
        Weight bv = kNegInf;
        const int starts = std::min<int>(opt_.fwd_starts, g_.num_vertices());
        for (int i = 0; i < starts && !dl.expired(); ++i)
        {
            Vertex s = so.out_order[static_cast<std::size_t>(i / 2)];
            if (!opt_.ranked_starts || i % 2 == 1)
                s = random_vertex();
            auto p = dfs_forward(so, {s}, opt_.dfs_stop, dl);
            const Weight v = path_value(p);
            if (v > bv)
            {
                bv = v;
                best = std::move(p);
            }
        }
        offer(best, bv);
        if (opt_.other_direction && !dl.expired())
        {
            auto p = best;
            int k = opt_.erase;
            if (2 * k > static_cast<int>(p.size()))
                k = static_cast<int>(p.size()) / 2;
            p.erase(p.begin(), p.begin() + k);
            p = dfs_backward(so, p, opt_.dfs_stop, dl);
            const Weight v = path_value(p);
            if (v > bv)
            {
                bv = v;
                best = std::move(p);
                offer(best, bv);
            }
        }
        return best;
    }

    std::vector<Vertex> dfs_forward_full(const SearchOrders& so) { return dfs_forward_full(so, deadline_); }

    std::vector<Vertex> dfs_backward_full(const SearchOrders& so, const Deadline& dl)
    {
        std::vector<Vertex> best;
        Weight bv = kNegInf;
        const int starts = std::min<int>(opt_.bwd_starts, g_.num_vertices());
        for (int i = 0; i < starts && !dl.expired(); ++i)
        {
            Vertex s = so.in_order[static_cast<std::size_t>(i / 2)];
            if (!opt_.ranked_starts || i % 2 == 1)
                s = random_vertex();
            auto p = dfs_backward(so, {s}, opt_.dfs_stop, dl);
            const Weight v = path_value(p);
            if (v > bv)
            {
                bv = v;
                best = std::move(p);
            }
        }
        if (best.empty())
            return best;
        offer(best, bv);
        if (opt_.other_direction && !dl.expired())
        {
            auto p = best;
            int k = opt_.erase;
            if (k > static_cast<int>(p.size()) / 2)
                k = static_cast<int>(p.size()) / 2;
            p.resize(p.size() - static_cast<std::size_t>(k));
            p = dfs_forward(so, p, opt_.dfs_stop, dl);
            const Weight v = path_value(p);
            if (v > bv)
            {
                bv = v;
                best = std::move(p);
                offer(best, bv);
            }
        }
        return best;
    }

    std::vector<Vertex> dfs_backward_full(const SearchOrders& so) { return dfs_backward_full(so, deadline_); }

    // ---- PTO search (2018 pto_search)
    // ---- the local search of the ILS: gap openings (pto_search) or, as a baseline on symmetric graphs, rotations
    std::vector<Vertex> local_search(const SearchOrders& so, const std::vector<Vertex>& start)
    {
        if (opt_.local_search == "rot")
            return rot_search(start);
        if (opt_.local_search == "re")
            return re_search(start);
        auto p = pto_search(so, start, opt_.pto_stop);
        if (opt_.local_search == "pto+re" && !deadline_.expired())
        {
            p = re_search(p);
            if (opt_.lk && !deadline_.expired())
                p = lk_search(std::move(p));
            if (opt_.re_polish && !deadline_.expired())
                p = xopt_polish(std::move(p));
        }
        return p;
    }

    // Baseline local search for symmetric graphs (every arc has its reverse, with the same weight), unrooted:
    // Posa rotations, extensions and insertions. The path is undirected; it lives in buf[lo, hi) with pos[v] its index
    // (-1: free). Extension: append a free neighbour at an end (Warnsdorff's rule; heaviest arc first on weighted
    // graphs). Rotation at the end t through a path neighbour x of t that is not t's path neighbour: join t to x and drop
    // the edge from x towards t, which reverses the segment between them; the vertex after x becomes the new end (a
    // random walk on paths with the same vertex set). Insertion: put one free vertex u, or two adjacent free vertices
    // u, v, between consecutive path vertices a, b when this gains weight (on a grid, a free vertex pair beside an edge
    // of the path). The search stops after rot_max rotations without a heavier path and returns the heaviest path seen.
    std::vector<Vertex> rot_search(const std::vector<Vertex>& start)
    {
        if (source_ != kNoVertex || has_negative_ || sym_ratio_ < 1.0 - 1e-12)
            throw std::invalid_argument("local_search=rot needs a symmetric unrooted graph without negative weights");
        ++res_.pto_searches;
        const auto N = static_cast<std::int64_t>(g_.num_vertices());
        auto& buf = rot_buf_;
        auto& pos = rot_pos_;
        buf.assign(static_cast<std::size_t>(2 * N + 2), 0);
        pos.assign(static_cast<std::size_t>(N), -1);
        std::int64_t lo = 0;
        std::int64_t hi = 0;
        auto place = [&](const std::vector<Vertex>& p) {
            for (std::int64_t i = lo; i < hi; ++i)
                pos[static_cast<std::size_t>(buf[static_cast<std::size_t>(i)])] = -1;
            lo = N - static_cast<std::int64_t>(p.size()) / 2;
            hi = lo + static_cast<std::int64_t>(p.size());
            for (std::int64_t i = lo; i < hi; ++i)
            {
                buf[static_cast<std::size_t>(i)] = p[static_cast<std::size_t>(i - lo)];
                pos[static_cast<std::size_t>(p[static_cast<std::size_t>(i - lo)])] = i;
            }
        };
        auto at = [&](std::int64_t i) { return buf[static_cast<std::size_t>(i)]; };
        auto is_free = [&](Vertex v) { return pos[static_cast<std::size_t>(v)] == -1; }; // -2: taken by an insertion
        auto wt = [&](Vertex a, Vertex b) { return *g_.arc_weight(a, b); };
        auto snapshot = [&] { return std::vector<Vertex>(buf.begin() + lo, buf.begin() + hi); };
        const bool unit = g_.is_unit_weight();
        auto free_deg = [&](Vertex v) {
            int c = 0;
            for (const auto& a : g_.out(v))
                c += is_free(a.v) ? 1 : 0;
            return c;
        };

        place(start);
        Weight cur = path_value(start);
        Weight best_val = cur;
        std::vector<Vertex> best = start;
        bool best_stale = false; // cur > value of `best`, snapshot pending

        // extend one end (side 0: the end at hi - 1, side 1: the end at lo); returns false if no free neighbour
        auto extend = [&](int side) {
            if (hi - lo == 0)
                return false;
            const Vertex t = side == 0 ? at(hi - 1) : at(lo);
            Vertex pick = kNoVertex;
            Weight pw = 0;
            long long best_key = 0;
            std::uint64_t ties = 0;
            for (const auto& a : g_.out(t))
            {
                if (!is_free(a.v))
                    continue;
                long long deg = free_deg(a.v);
                if (deg == 0)
                    deg = 1LL << 40; // dead ends last
                const long long key = unit ? deg : -a.w * (1LL << 42) + deg;
                if (pick == kNoVertex || key < best_key)
                {
                    pick = a.v;
                    pw = a.w;
                    best_key = key;
                    ties = 1;
                }
                else if (key == best_key && rng_.below(++ties) == 0)
                {
                    pick = a.v;
                    pw = a.w;
                }
            }
            if (pick == kNoVertex || (!unit && pw <= 0))
                return false;
            if (side == 0)
            {
                if (hi >= 2 * N + 2)
                    place(snapshot());
                buf[static_cast<std::size_t>(hi)] = pick;
                pos[static_cast<std::size_t>(pick)] = hi++;
            }
            else
            {
                if (lo <= 0)
                    place(snapshot());
                buf[static_cast<std::size_t>(--lo)] = pick;
                pos[static_cast<std::size_t>(pick)] = lo;
            }
            cur += pw;
            return true;
        };
        // one sweep of insertions of one or two free vertices between consecutive path vertices (greedy, no conflicts)
        std::vector<char> edge_used;
        std::vector<std::pair<std::int64_t, std::vector<Vertex>>> ins; // (index of a, vertices to put after it)
        auto insert_sweep = [&] {
            const auto k = hi - lo;
            if (k < 2)
                return false;
            edge_used.assign(static_cast<std::size_t>(k), 0);
            ins.clear();
            std::vector<Vertex> taken;
            for (Vertex u = 0; u < static_cast<Vertex>(N); ++u)
            {
                if (!is_free(u))
                    continue;
                bool done = false;
                for (const auto& au : g_.out(u))
                {
                    const std::int64_t ia = pos[static_cast<std::size_t>(au.v)];
                    if (done || ia < 0)
                        continue;
                    for (int dir = -1; dir <= 1 && !done; dir += 2)
                    {
                        const std::int64_t ib = ia + dir;
                        if (ib < lo || ib >= hi)
                            continue;
                        const std::int64_t e = std::min(ia, ib) - lo; // edge (e, e + 1) of the path
                        if (edge_used[static_cast<std::size_t>(e)])
                            continue;
                        const Vertex b = at(ib);
                        const Weight wab = wt(au.v, b);
                        // one vertex: a - u - b
                        if (auto wub = g_.arc_weight(u, b); wub && au.w + *wub - wab > 0)
                        {
                            cur += au.w + *wub - wab;
                            ins.push_back({std::min(ia, ib), dir > 0 ? std::vector<Vertex>{u} : std::vector<Vertex>{u}});
                            edge_used[static_cast<std::size_t>(e)] = 1;
                            pos[static_cast<std::size_t>(u)] = -2; // taken
                            taken.push_back(u);
                            done = true;
                            break;
                        }
                        // two vertices: a - u - v - b
                        for (const auto& uv : g_.out(u))
                        {
                            if (!is_free(uv.v) || uv.v == u)
                                continue;
                            auto wvb = g_.arc_weight(uv.v, b);
                            if (!wvb || au.w + uv.w + *wvb - wab <= 0)
                                continue;
                            cur += au.w + uv.w + *wvb - wab;
                            // listed in path order after index min(ia, ib)
                            ins.push_back({std::min(ia, ib), dir > 0 ? std::vector<Vertex>{u, uv.v} : std::vector<Vertex>{uv.v, u}});
                            edge_used[static_cast<std::size_t>(e)] = 1;
                            pos[static_cast<std::size_t>(u)] = -2;
                            pos[static_cast<std::size_t>(uv.v)] = -2;
                            taken.push_back(u);
                            taken.push_back(uv.v);
                            done = true;
                            break;
                        }
                    }
                }
            }
            if (ins.empty())
                return false;
            std::ranges::sort(ins, {}, &std::pair<std::int64_t, std::vector<Vertex>>::first);
            std::vector<Vertex> p;
            p.reserve(static_cast<std::size_t>(k) + taken.size());
            std::size_t j = 0;
            for (std::int64_t i = lo; i < hi; ++i)
            {
                p.push_back(at(i));
                for (; j < ins.size() && ins[j].first == i; ++j)
                    p.insert(p.end(), ins[j].second.begin(), ins[j].second.end());
            }
            for (Vertex x : taken)
                pos[static_cast<std::size_t>(x)] = -1;
            place(p);
            return true;
        };
        // one random rotation at a random end; returns false if neither end has a rotation
        auto rotate = [&] {
            if (hi - lo < 3)
                return false;
            for (int attempt = 0; attempt < 2; ++attempt)
            {
                const int side = static_cast<int>(rng_.below(2)) ^ attempt;
                const Vertex t = side == 0 ? at(hi - 1) : at(lo);
                const std::int64_t skip = side == 0 ? hi - 2 : lo + 1; // t's path neighbour
                Vertex x = kNoVertex;
                Weight wxt = 0;
                std::uint64_t cnt = 0;
                for (const auto& a : g_.out(t))
                {
                    const std::int64_t ix = pos[static_cast<std::size_t>(a.v)];
                    if (ix < 0 || ix == skip)
                        continue;
                    if (rng_.below(++cnt) == 0)
                    {
                        x = a.v;
                        wxt = a.w;
                    }
                }
                if (x == kNoVertex)
                    continue;
                const std::int64_t ix = pos[static_cast<std::size_t>(x)];
                std::int64_t l = 0;
                std::int64_t r = 0;
                if (side == 0)
                {
                    cur += wxt - wt(x, at(ix + 1));
                    l = ix + 1;
                    r = hi - 1;
                }
                else
                {
                    cur += wxt - wt(at(ix - 1), x);
                    l = lo;
                    r = ix - 1;
                }
                std::reverse(buf.begin() + l, buf.begin() + r + 1);
                for (std::int64_t i = l; i <= r; ++i)
                    pos[static_cast<std::size_t>(at(i))] = i;
                ++res_.open.openings;
                return true;
            }
            return false;
        };

        std::int64_t since = 0;
        std::int64_t rotations = 0;
        auto note = [&] {
            if (cur > best_val)
            {
                best_val = cur;
                best_stale = true;
                since = 0;
                record(cur);
            }
        };
        while (!deadline_.expired() && since < opt_.rot_max)
        {
            while (extend(0) || extend(1))
                note();
            if (rotations % 32 == 0 && insert_sweep())
            {
                note();
                continue;
            }
            if (best_stale)
            {
                best = snapshot();
                best_stale = false;
            }
            if (!rotate())
                break;
            ++rotations;
            ++since;
            note(); // a rotation can gain on weighted graphs
        }
        if (best_stale)
            best = snapshot();
        for (std::int64_t i = lo; i < hi; ++i)
            pos[static_cast<std::size_t>(at(i))] = -1;
        offer(best, best_val);
        return best;
    }

    // candidate lists for xopt_polish: the re_cand heaviest out-arcs and in-arcs of every vertex
    void build_candidates()
    {
        if (!cand_out_.empty() || g_.num_vertices() == 0)
            return;
        const auto n = static_cast<std::size_t>(g_.num_vertices());
        const auto K = static_cast<std::size_t>(std::max<std::int64_t>(1, opt_.re_cand));
        cand_out_.assign(n, {});
        cand_in_.assign(n, {});
        auto top = [&](std::span<const Arc> arcs, std::vector<Arc>& out) {
            out.assign(arcs.begin(), arcs.end());
            const auto k = std::min(K, out.size());
            std::partial_sort(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(k), out.end(),
                              [](const Arc& a, const Arc& b) { return a.w > b.w; });
            out.resize(k);
        };
        for (Vertex v = 0; v < g_.num_vertices(); ++v)
        {
            top(g_.out(v), cand_out_[static_cast<std::size_t>(v)]);
            top(g_.in(v), cand_in_[static_cast<std::size_t>(v)]);
        }
    }

    // Arc-exchange polish of a path on a weighted graph (first improvement until no move gains):
    //  - segment swap A B C D -> A C B D (orientation kept, so valid in any digraph; Or-opt is the case of a short B
    //    or C): new arcs a -> c0 (c0 among the heaviest out-arcs of a) and y -> b0 (y among the heaviest in-arcs of b0),
    //    plus the arc from the end of B to the start of D if D is not empty;
    //  - 2-opt on fully symmetric graphs: reverse p_{i+1}..p_j, new arcs p_i - p_j (candidate) and p_{i+1} - p_{j+1}.
    // A rooted path keeps its first vertex (A is never empty).
    std::vector<Vertex> xopt_polish(std::vector<Vertex> p)
    {
        if (g_.is_unit_weight() || p.size() < 4)
            return p;
        build_candidates();
        const bool sym = source_ == kNoVertex && fully_symmetric();
        const auto n = static_cast<std::size_t>(g_.num_vertices());
        auto& pos = xpos_;
        pos.assign(n, -1);
        auto reindex = [&] {
            for (std::size_t i = 0; i < p.size(); ++i)
                pos[static_cast<std::size_t>(p[i])] = static_cast<std::int64_t>(i);
        };
        reindex();
        auto wt = [&](Vertex a, Vertex b) { return *g_.arc_weight(a, b); };
        Weight gained = 0;
        std::vector<Vertex> tmp;
        auto reindex_range = [&](std::int64_t l, std::int64_t r) { // positions l..r changed
            for (std::int64_t q = l; q <= r; ++q)
                pos[static_cast<std::size_t>(p[static_cast<std::size_t>(q)])] = q;
        };
        // one improving move at position i (A ends at p_i); true if applied
        auto try_at = [&](std::int64_t i) {
            const auto k = static_cast<std::int64_t>(p.size());
            const Vertex a = p[static_cast<std::size_t>(i)];
            const Vertex b0 = p[static_cast<std::size_t>(i + 1)];
            const Weight wab = wt(a, b0);
            for (const auto& ac : cand_out_[static_cast<std::size_t>(a)])
            {
                const std::int64_t j1 = pos[static_cast<std::size_t>(ac.v)]; // C starts at p_{j1}
                if (j1 <= i + 1)
                    continue;
                const Vertex bj = p[static_cast<std::size_t>(j1 - 1)]; // B = p_{i+1}..p_{j1-1}
                const Weight g1 = ac.w - wab - wt(bj, ac.v);
                // segment swap: C = p_{j1}..p_l with y = p_l -> b0
                for (const auto& yb : cand_in_[static_cast<std::size_t>(b0)])
                {
                    const std::int64_t l = pos[static_cast<std::size_t>(yb.v)];
                    if (l < j1)
                        continue;
                    Weight g = g1 + yb.w;
                    if (l + 1 < k)
                    {
                        const Vertex d0 = p[static_cast<std::size_t>(l + 1)];
                        const auto wbd = g_.arc_weight(bj, d0);
                        if (!wbd)
                            continue;
                        g += *wbd - wt(yb.v, d0);
                    }
                    if (g > 0)
                    {
                        tmp.assign(p.begin() + j1, p.begin() + l + 1);
                        tmp.insert(tmp.end(), p.begin() + i + 1, p.begin() + j1);
                        std::copy(tmp.begin(), tmp.end(), p.begin() + i + 1);
                        reindex_range(i + 1, l);
                        gained += g;
                        return true;
                    }
                }
                // 2-opt (symmetric): new arcs a - p_j (p_j = ac.v at index j = j1) and p_{i+1} - p_{j+1}
                if (sym)
                {
                    const std::int64_t j = j1;
                    Weight g = ac.w - wab;
                    if (j + 1 < k)
                    {
                        const Vertex d = p[static_cast<std::size_t>(j + 1)];
                        const auto wbd = g_.arc_weight(b0, d);
                        if (!wbd)
                            continue;
                        g += *wbd - wt(ac.v, d);
                    }
                    if (g > 0)
                    {
                        std::reverse(p.begin() + i + 1, p.begin() + j + 1);
                        reindex_range(i + 1, j);
                        gained += g;
                        return true;
                    }
                }
            }
            return false;
        };
        // passes over the path; after a move at i, position i is tried again; stop after a pass without a move
        bool improved = true;
        std::int64_t steps = 0;
        while (improved && !deadline_.expired())
        {
            improved = false;
            for (std::int64_t i = 0; i + 2 < static_cast<std::int64_t>(p.size()); ++i)
            {
                if ((++steps & 1023) == 0 && deadline_.expired())
                    break;
                while (try_at(i))
                    improved = true;
            }
        }
        for (Vertex v : p)
            pos[static_cast<std::size_t>(v)] = -1;
        if (gained > 0)
            offer(p, path_value(p));
        return p;
    }

    // Lin-Kernighan with kicks (iterated LK) for weighted, fully symmetric, unrooted graphs (2026-12-08). On a fixed
    // vertex set the problem is a travelling-salesman problem: the path plus a dummy vertex D, joined to every vertex by
    // an edge of weight 0, is a tour of the same weight (a Posa rotation is a 2-opt move through D). A missing edge
    // weighs -M, with M more than twice the range of any tour's weight, so a tour that is not lighter than a valid tour
    // is valid. Lin-Kernighan (Lin and Kernighan 1973) chains 2-opt moves: remove t1-t2, add t2-t3 (t3 among the
    // re_cand heaviest neighbours of t2, or D), remove t3-t4 and close with t4-t1; the chain goes on from t2 := t4 while
    // the partial gain stays positive (an added edge is never removed, at most lk_depth moves), and its heaviest closed
    // prefix is kept. Every first move is tried, deeper ones take the best by one-step lookahead. Don't-look bits: only
    // vertices next to a change are tried again. The kick is a double bridge (two adjacent segments swap places,
    // A B C D -> A C B D), kept if the tour after Lin-Kernighan is not lighter (Martin, Otto and Felten 1992; Applegate,
    // Cook and Rohe 2003). Stops after lk_stall times the tour length kicks without a heavier tour. The tour is an array;
    // every change is a logged segment reversal, so a rejected kick is undone by reversing back.
    std::vector<Vertex> lk_search(std::vector<Vertex> p)
    {
        if (g_.is_unit_weight() || source_ != kNoVertex || p.size() < 8 || !fully_symmetric())
            return p;
        build_candidates();
        const Vertex N = g_.num_vertices();
        const Vertex D = N;
        const auto K = static_cast<std::int64_t>(p.size()) + 1;
        if (lk_maxabs_ < 0)
        {
            lk_maxabs_ = 1;
            for (Vertex u = 0; u < N; ++u)
                for (const auto& a : g_.out(u))
                    lk_maxabs_ = std::max<Weight>(lk_maxabs_, a.w < 0 ? -a.w : a.w);
        }
        if (lk_maxabs_ > (Weight{1} << 52) / (4 * K)) // the penalty would overflow
            return p;
        const Weight M = 2 * K * lk_maxabs_ + 1;
        auto& t = lk_tour_;
        auto& pos = lk_pos_;
        t = p;
        t.push_back(D);
        pos.assign(static_cast<std::size_t>(N) + 1, -1);
        for (std::int64_t i = 0; i < K; ++i)
            pos[static_cast<std::size_t>(t[static_cast<std::size_t>(i)])] = i;
        auto P = [&](Vertex v) { return pos[static_cast<std::size_t>(v)]; };
        auto T = [&](std::int64_t i) { return t[static_cast<std::size_t>(i)]; };
        auto W = [&](Vertex a, Vertex b) -> Weight {
            if (a == D || b == D)
                return 0;
            const auto x = g_.arc_weight(a, b);
            return x ? *x : -M;
        };
        auto succ = [&](Vertex v) {
            const auto i = P(v) + 1;
            return T(i == K ? 0 : i);
        };
        auto pred = [&](Vertex v) {
            const auto i = P(v);
            return T(i == 0 ? K - 1 : i - 1);
        };
        std::vector<std::pair<std::int64_t, std::int64_t>> log; // reversed intervals since the last kick
        auto flip = [&](std::int64_t i, std::int64_t j) {       // reverse the forward cyclic interval i..j
            std::int64_t len = j - i;
            if (len < 0)
                len += K;
            ++len;
            for (std::int64_t s = 0; s < len / 2; ++s)
            {
                auto a = i + s;
                if (a >= K)
                    a -= K;
                auto b = j - s;
                if (b < 0)
                    b += K;
                std::swap(t[static_cast<std::size_t>(a)], t[static_cast<std::size_t>(b)]);
                pos[static_cast<std::size_t>(T(a))] = a;
                pos[static_cast<std::size_t>(T(b))] = b;
            }
        };
        auto rev_exact = [&](std::int64_t i, std::int64_t j) {
            flip(i, j);
            log.emplace_back(i, j);
        };
        auto rev = [&](std::int64_t i, std::int64_t j) { // the same tour, reversing the shorter side
            std::int64_t len = j - i;
            if (len < 0)
                len += K;
            ++len;
            if (len == K)
                return;
            if (2 * len > K)
                rev_exact(j + 1 == K ? 0 : j + 1, i == 0 ? K - 1 : i - 1);
            else
                rev_exact(i, j);
        };
        auto undo_to = [&](std::size_t L) {
            while (log.size() > L)
            {
                flip(log.back().first, log.back().second);
                log.pop_back();
            }
        };
        const auto depth_max = std::max<std::int64_t>(1, opt_.lk_depth);
        std::vector<std::pair<Vertex, Vertex>> added; // edges added by the current chain
        std::vector<Vertex> touched;                  // endpoints of the changed edges, for the don't-look bits
        auto is_added = [&](Vertex a, Vertex b) {
            for (const auto& [x, y] : added)
                if ((x == a && y == b) || (x == b && y == a))
                    return true;
            return false;
        };
        struct Cand
        {
            Vertex t3, t4;
            Weight gstar, look;
        };
        std::vector<Cand> cands;
        const std::int64_t maxrev = opt_.lk_maxrev;
        // the moves from t1 with t2 its tour neighbour; G = gain so far without the closing edge t2-t1
        auto gather = [&](Vertex t1, Vertex t2, Weight G, std::vector<Cand>& out) {
            out.clear();
            if (t2 == D)
                return;
            const bool fwd = succ(t1) == t2;
            auto consider = [&](Vertex t3, Weight w23) {
                if (t3 == t1 || t3 == t2 || P(t3) < 0) // P < 0: not on the path (free vertices stay out)
                    return;
                const Weight gstar = G + w23;
                if (gstar <= 0)
                    return;
                const Vertex t4 = fwd ? pred(t3) : succ(t3);
                if (t4 == t2 || is_added(t3, t4))
                    return;
                if (maxrev > 0) // the move reverses t2..t4 (or the other side, whichever is shorter)
                {
                    std::int64_t len = fwd ? P(t4) - P(t2) : P(t2) - P(t4);
                    if (len < 0)
                        len += K;
                    ++len;
                    if (std::min(len, K - len) > maxrev)
                        return;
                }
                out.push_back({t3, t4, gstar, gstar - W(t3, t4)});
            };
            for (const auto& a : cand_out_[static_cast<std::size_t>(t2)])
                consider(a.v, a.w);
            consider(D, 0);
        };
        std::int64_t steps = 0;
        bool timeout = false;
        // one Lin-Kernighan chain; returns its gain (> 0, the tour is left at the heaviest closed prefix) or 0
        auto chain = [&](Vertex t1, Vertex t2) -> Weight {
            const std::size_t L0 = log.size();
            const std::size_t T0 = touched.size();
            const Weight G0 = -W(t1, t2);
            std::vector<Cand> first;
            gather(t1, t2, G0, first);
            std::ranges::sort(first, [](const Cand& a, const Cand& b) { return a.look > b.look; });
            for (const Cand& c1 : first)
            {
                added.clear();
                Weight best = 0;
                std::size_t best_log = L0;
                std::size_t best_touched = T0;
                Vertex a2 = t2;
                Cand c = c1;
                for (std::int64_t level = 0;;)
                {
                    const bool fwd = succ(t1) == a2;
                    added.emplace_back(a2, c.t3);
                    if (fwd)
                        rev(P(a2), P(c.t4));
                    else
                        rev(P(c.t4), P(a2));
                    touched.push_back(a2);
                    touched.push_back(c.t3);
                    touched.push_back(c.t4);
                    const Weight G = c.gstar - W(c.t3, c.t4);
                    const Weight closed = G + W(c.t4, t1);
                    if (closed > best)
                    {
                        best = closed;
                        best_log = log.size();
                        best_touched = touched.size();
                    }
                    a2 = c.t4;
                    if (++level >= depth_max)
                        break;
                    if ((++steps & 255) == 0 && deadline_.expired())
                    {
                        timeout = true;
                        break;
                    }
                    gather(t1, a2, G, cands);
                    if (cands.empty())
                        break;
                    c = *std::ranges::max_element(cands, {}, &Cand::look);
                }
                if (best > 0)
                {
                    undo_to(best_log);
                    touched.resize(best_touched);
                    return best;
                }
                undo_to(L0);
                touched.resize(T0);
                if (timeout)
                    break;
            }
            return 0;
        };
        std::deque<Vertex> queue;
        std::vector<char> in_queue(static_cast<std::size_t>(N) + 1, 0);
        auto push = [&](Vertex v) {
            if (!in_queue[static_cast<std::size_t>(v)])
            {
                in_queue[static_cast<std::size_t>(v)] = 1;
                queue.push_back(v);
            }
        };
        auto run_lk = [&]() -> Weight {
            Weight total = 0;
            while (!queue.empty() && !timeout)
            {
                const Vertex v = queue.front();
                queue.pop_front();
                in_queue[static_cast<std::size_t>(v)] = 0;
                for (int side = 0; side < 2; ++side)
                {
                    touched.clear();
                    const Weight g = chain(v, side == 0 ? succ(v) : pred(v));
                    if (g > 0)
                    {
                        total += g;
                        push(v);
                        for (Vertex u : touched)
                            push(u);
                        break;
                    }
                }
            }
            for (Vertex v : queue)
                in_queue[static_cast<std::size_t>(v)] = 0;
            queue.clear();
            return total;
        };
        const Weight start_value = path_value(p);
        Weight value = start_value;
        for (std::int64_t i = 0; i < K; ++i)
            push(T(i));
        value += run_lk();
        log.clear();
        const auto stall_max = static_cast<std::int64_t>(opt_.lk_stall * static_cast<double>(K));
        const auto seg = std::clamp<std::int64_t>(opt_.lk_seg, 1, (K / 2 - 2) / 2);
        std::int64_t stall = 0;
        while (stall < stall_max && !timeout && !deadline_.expired())
        {
            log.clear();
            const auto L1 = 1 + static_cast<std::int64_t>(rng_.below(static_cast<std::uint64_t>(seg)));
            const auto L2 = 1 + static_cast<std::int64_t>(rng_.below(static_cast<std::uint64_t>(seg)));
            const auto i = static_cast<std::int64_t>(rng_.below(static_cast<std::uint64_t>(K)));
            auto at = [&](std::int64_t q) { return q % K; };
            const Vertex a = T(i), b0 = T(at(i + 1)), b1 = T(at(i + L1)), c0 = T(at(i + L1 + 1)), c1 = T(at(i + L1 + L2)),
                         d0 = T(at(i + L1 + L2 + 1));
            const Weight delta = W(a, c0) + W(c1, b0) + W(b1, d0) - W(a, b0) - W(b1, c0) - W(c1, d0);
            rev_exact(at(i + 1), at(i + L1 + L2)); // B C -> C^r B^r
            rev_exact(at(i + 1), at(i + L2));      // C^r -> C
            rev_exact(at(i + L2 + 1), at(i + L1 + L2)); // B^r -> B
            for (Vertex v : {a, b0, b1, c0, c1, d0})
                push(v);
            ++res_.lk_kicks;
            const Weight g = delta + run_lk();
            if (g < 0 || timeout)
            {
                undo_to(0);
                ++stall;
                continue;
            }
            value += g;
            if (g > 0)
            {
                stall = 0;
                ++res_.lk_improvements;
            }
            else
                ++stall;
        }
        log.clear();
        std::vector<Vertex> out;
        out.reserve(p.size());
        for (std::int64_t q = P(D) + 1; q < P(D) + K; ++q) // the path: the tour from D's successor to its predecessor
            out.push_back(T(q < K ? q : q - K));
        if (value > start_value)
        {
            const Weight check = path_value(out);
            if (check != value) // never expected: fall back to the input path
                return p;
            offer(out, value);
            return out;
        }
        return p;
    }

    // every arc has its reverse with the same weight (zero weights included): Posa rotations reverse path segments
    bool fully_symmetric()
    {
        if (fully_symmetric_ < 0)
        {
            fully_symmetric_ = 1;
            for (Vertex u = 0; u < g_.num_vertices() && fully_symmetric_ == 1; ++u)
                for (const auto& a : g_.out(u))
                    if (auto r = g_.arc_weight(a.v, u); !r || *r != a.w)
                    {
                        fully_symmetric_ = 0;
                        break;
                    }
        }
        return fully_symmetric_ == 1;
    }
    double mean_positive_weight()
    {
        if (mean_pos_w_ < 0)
        {
            double s = 0;
            std::size_t c = 0;
            for (Vertex u = 0; u < g_.num_vertices(); ++u)
                for (const auto& a : g_.out(u))
                    if (a.w > 0)
                    {
                        s += static_cast<double>(a.w);
                        ++c;
                    }
            mean_pos_w_ = c > 0 ? s / static_cast<double>(c) : 1.0;
        }
        return mean_pos_w_;
    }

    // Rotation-extension local search, for any digraph, rooted or not. The path lives in buf[lo, hi), pos[v] its index
    // (-1: free). Extension: append a free out-neighbour of the end, or prepend a free in-neighbour of the start
    // (Warnsdorff's rule; heaviest positive arc first on weighted graphs). Directed rotation at the end t = p_k: arcs
    // t -> p_i and p_{i-1} -> p_j (i < j <= k) turn the path into p_lo..p_{i-1}, p_j..p_k, p_i..p_{j-1}, on the same
    // vertices, with the new end p_{j-1}; if p_i is the first vertex (unrooted only), the path closes into a cycle that
    // is cut before a random p_j. Mirrored at the start with in-arcs (unrooted only). On fully symmetric graphs, half
    // of the rotations are Posa rotations (join the end to a path neighbour and reverse the segment after it). On
    // weighted graphs a rotation that loses d is accepted with probability exp(-d / temp), temp = re_temp times the mean
    // positive arc weight. Insertions of one or two free vertices between consecutive path vertices are tried
    // periodically. Stops after re_max rotations without a heavier path; returns the heaviest path seen.
    std::vector<Vertex> re_search(const std::vector<Vertex>& start)
    {
        ++res_.pto_searches;
        const auto N = static_cast<std::int64_t>(g_.num_vertices());
        if (start.empty() || N == 0)
            return start;
        auto& buf = rot_buf_;
        auto& pos = rot_pos_;
        auto& tmp = re_tmp_;
        buf.assign(static_cast<std::size_t>(2 * N + 2), 0);
        pos.assign(static_cast<std::size_t>(N), -1);
        std::int64_t lo = 0;
        std::int64_t hi = 0;
        auto at = [&](std::int64_t i) { return buf[static_cast<std::size_t>(i)]; };
        auto setp = [&](std::int64_t i, Vertex v) {
            buf[static_cast<std::size_t>(i)] = v;
            pos[static_cast<std::size_t>(v)] = i;
        };
        auto place = [&](const std::vector<Vertex>& p) {
            for (std::int64_t i = lo; i < hi; ++i)
                pos[static_cast<std::size_t>(at(i))] = -1;
            lo = N - static_cast<std::int64_t>(p.size()) / 2;
            hi = lo + static_cast<std::int64_t>(p.size());
            for (std::int64_t i = lo; i < hi; ++i)
                setp(i, p[static_cast<std::size_t>(i - lo)]);
        };
        auto is_free = [&](Vertex v) { return pos[static_cast<std::size_t>(v)] == -1; }; // -2: taken by an insertion
        auto wt = [&](Vertex a, Vertex b) { return *g_.arc_weight(a, b); };
        auto snapshot = [&] { return std::vector<Vertex>(buf.begin() + lo, buf.begin() + hi); };
        const bool unit = g_.is_unit_weight();
        const bool rooted = source_ != kNoVertex;
        const bool posa = !rooted && fully_symmetric();
        const double temp = unit ? 0.0 : opt_.re_temp * mean_positive_weight();
        auto free_deg_out = [&](Vertex v) {
            int c = 0;
            for (const auto& a : g_.out(v))
                c += is_free(a.v) ? 1 : 0;
            return c;
        };
        auto free_deg_in = [&](Vertex v) {
            int c = 0;
            for (const auto& a : g_.in(v))
                c += is_free(a.v) ? 1 : 0;
            return c;
        };

        place(start);
        Weight cur = path_value(start);
        Weight best_val = cur;
        std::vector<Vertex> best = start;
        bool best_stale = false;

        // extend the end (side 0) or the start (side 1, unrooted only) by a free neighbour; false if there is none
        auto extend = [&](int side) {
            if (side == 1 && rooted)
                return false;
            const Vertex t = side == 0 ? at(hi - 1) : at(lo);
            Vertex pick = kNoVertex;
            Weight pw = 0;
            long long best_key = 0;
            std::uint64_t ties = 0;
            for (const auto& a : side == 0 ? g_.out(t) : g_.in(t))
            {
                if (!is_free(a.v) || (!unit && a.w <= 0))
                    continue;
                long long deg = side == 0 ? free_deg_out(a.v) : free_deg_in(a.v);
                if (deg == 0)
                    deg = 1LL << 40; // dead ends last
                const long long key = unit ? deg : -a.w * (1LL << 42) + deg;
                if (pick == kNoVertex || key < best_key)
                {
                    pick = a.v;
                    pw = a.w;
                    best_key = key;
                    ties = 1;
                }
                else if (key == best_key && rng_.below(++ties) == 0)
                {
                    pick = a.v;
                    pw = a.w;
                }
            }
            if (pick == kNoVertex)
                return false;
            if (side == 0)
            {
                if (hi >= 2 * N + 2)
                    place(snapshot());
                setp(hi++, pick);
            }
            else
            {
                if (lo <= 0)
                    place(snapshot());
                setp(--lo, pick);
            }
            cur += pw;
            return true;
        };
        // one sweep of insertions a -> u -> b or a -> u -> v -> b of free vertices between consecutive path vertices
        std::vector<char> edge_used;
        std::vector<std::pair<std::int64_t, std::vector<Vertex>>> ins;
        auto insert_sweep = [&] {
            const auto k = hi - lo;
            if (k < 2)
                return false;
            edge_used.assign(static_cast<std::size_t>(k), 0);
            ins.clear();
            std::vector<Vertex> taken;
            for (Vertex u = 0; u < static_cast<Vertex>(N); ++u)
            {
                if (!is_free(u))
                    continue;
                bool done = false;
                for (const auto& au : g_.in(u)) // au.v -> u
                {
                    const std::int64_t ia = pos[static_cast<std::size_t>(au.v)];
                    if (ia < 0 || ia + 1 >= hi || edge_used[static_cast<std::size_t>(ia - lo)])
                        continue;
                    const Vertex b = at(ia + 1);
                    const Weight wab = wt(au.v, b);
                    if (auto wub = g_.arc_weight(u, b); wub && au.w + *wub - wab > 0)
                    {
                        cur += au.w + *wub - wab;
                        ins.push_back({ia, {u}});
                        edge_used[static_cast<std::size_t>(ia - lo)] = 1;
                        pos[static_cast<std::size_t>(u)] = -2;
                        taken.push_back(u);
                        done = true;
                    }
                    else
                        for (const auto& uv : g_.out(u))
                        {
                            if (!is_free(uv.v) || uv.v == u)
                                continue;
                            auto wvb = g_.arc_weight(uv.v, b);
                            if (!wvb || au.w + uv.w + *wvb - wab <= 0)
                                continue;
                            cur += au.w + uv.w + *wvb - wab;
                            ins.push_back({ia, {u, uv.v}});
                            edge_used[static_cast<std::size_t>(ia - lo)] = 1;
                            pos[static_cast<std::size_t>(u)] = -2;
                            pos[static_cast<std::size_t>(uv.v)] = -2;
                            taken.push_back(u);
                            taken.push_back(uv.v);
                            done = true;
                            break;
                        }
                    if (done)
                        break;
                }
            }
            if (ins.empty())
                return false;
            std::ranges::sort(ins, {}, &std::pair<std::int64_t, std::vector<Vertex>>::first);
            std::vector<Vertex> p;
            p.reserve(static_cast<std::size_t>(k) + taken.size());
            std::size_t j = 0;
            for (std::int64_t i = lo; i < hi; ++i)
            {
                p.push_back(at(i));
                for (; j < ins.size() && ins[j].first == i; ++j)
                    p.insert(p.end(), ins[j].second.begin(), ins[j].second.end());
            }
            for (Vertex x : taken)
                pos[static_cast<std::size_t>(x)] = -1;
            place(p);
            return true;
        };
        std::int64_t since = 0; // rotations since the last heavier path
        // re_cool: the temperature halves every re_max / 4 rotations without a heavier path (explore while improving,
        // turn greedy before stopping); a new best restores it
        auto accept = [&](Weight d) {
            if (d >= 0)
                return true;
            if (temp <= 0)
                return false;
            const double t = opt_.re_cool ? temp * std::exp2(-4.0 * static_cast<double>(since) / static_cast<double>(std::max<std::int64_t>(1, opt_.re_max))) : temp;
            return rng_.uniform01() < std::exp(static_cast<double>(d) / t);
        };
        // buf[l..r] := buf[a..b] followed by buf[c..d] (two adjacent blocks, swapped), positions updated
        auto swap_blocks = [&](std::int64_t l, std::int64_t mid, std::int64_t r) { // [l, mid) and [mid, r] swap
            tmp.assign(buf.begin() + mid, buf.begin() + r + 1);
            tmp.insert(tmp.end(), buf.begin() + l, buf.begin() + mid);
            for (std::int64_t i = l; i <= r; ++i)
                setp(i, tmp[static_cast<std::size_t>(i - l)]);
        };
        auto reverse_range = [&](std::int64_t l, std::int64_t r) {
            std::reverse(buf.begin() + l, buf.begin() + r + 1);
            for (std::int64_t i = l; i <= r; ++i)
                pos[static_cast<std::size_t>(at(i))] = i;
        };
        // a uniformly random arc of `arcs` whose other end lies on the path at an index in [a, b]
        auto pick_on_path = [&](std::span<const Arc> arcs, std::int64_t a, std::int64_t b) {
            const Arc* pick = nullptr;
            std::uint64_t cnt = 0;
            for (const auto& x : arcs)
            {
                const std::int64_t ix = pos[static_cast<std::size_t>(x.v)];
                if (ix >= a && ix <= b && rng_.below(++cnt) == 0)
                    pick = &x;
            }
            return pick;
        };
        // one rotation attempt; returns 0 if none is possible at either end, 1 if rejected, 2 if applied
        auto rotate = [&]() -> int {
            const std::int64_t k = hi - 1;
            if (k - lo < 2)
                return 0;
            bool any = false;
            for (int attempt = 0; attempt < 2; ++attempt)
            {
                const int side = rooted ? 0 : (static_cast<int>(rng_.below(2)) ^ attempt);
                if (rooted && attempt == 1)
                    break;
                if (posa && rng_.below(2) == 0)
                {
                    if (side == 0) // end t, neighbour x = p_i (i <= k - 2): p_lo..p_i, p_k, ..., p_{i+1}
                    {
                        const Vertex t = at(k);
                        const Arc* x = pick_on_path(g_.out(t), lo, k - 2);
                        if (x == nullptr)
                            continue;
                        any = true;
                        const std::int64_t i = pos[static_cast<std::size_t>(x->v)];
                        const Weight d = x->w - wt(x->v, at(i + 1));
                        if (!accept(d))
                            return 1;
                        reverse_range(i + 1, k);
                        cur += d;
                        return 2;
                    }
                    const Vertex s = at(lo); // start s, neighbour x = p_i (i >= lo + 2): p_{i-1}, ..., p_lo, p_i, ...
                    const Arc* x = pick_on_path(g_.out(s), lo + 2, k);
                    if (x == nullptr)
                        continue;
                    any = true;
                    const std::int64_t i = pos[static_cast<std::size_t>(x->v)];
                    const Weight d = x->w - wt(at(i - 1), x->v);
                    if (!accept(d))
                        return 1;
                    reverse_range(lo, i - 1);
                    cur += d;
                    return 2;
                }
                if (side == 0)
                {
                    const Vertex t = at(k);
                    const Arc* x = pick_on_path(g_.out(t), lo, k - 1); // t -> p_i
                    if (x == nullptr)
                        continue;
                    const std::int64_t i = pos[static_cast<std::size_t>(x->v)];
                    if (i == lo)
                    {
                        if (rooted)
                            continue;
                        any = true;
                        const auto j = static_cast<std::int64_t>(lo + 1 + static_cast<std::int64_t>(rng_.below(static_cast<std::uint64_t>(k - lo))));
                        const Weight d = x->w - wt(at(j - 1), at(j));
                        if (!accept(d))
                            return 1;
                        swap_blocks(lo, j, k); // p_j..p_k, p_lo..p_{j-1}
                        cur += d;
                        return 2;
                    }
                    const Vertex a = at(i - 1);
                    const Arc* y = pick_on_path(g_.out(a), i + 1, k); // p_{i-1} -> p_j
                    if (y == nullptr)
                        continue;
                    any = true;
                    const std::int64_t j = pos[static_cast<std::size_t>(y->v)];
                    const Weight d = y->w + x->w - wt(a, x->v) - wt(at(j - 1), y->v);
                    if (!accept(d))
                        return 1;
                    swap_blocks(i, j, k); // p_j..p_k, p_i..p_{j-1}
                    cur += d;
                    return 2;
                }
                const Vertex s = at(lo);
                const Arc* x = pick_on_path(g_.in(s), lo + 1, k); // p_i -> s
                if (x == nullptr)
                    continue;
                const std::int64_t i = pos[static_cast<std::size_t>(x->v)];
                if (i == k)
                {
                    any = true;
                    const auto j = static_cast<std::int64_t>(lo + static_cast<std::int64_t>(rng_.below(static_cast<std::uint64_t>(k - lo))));
                    const Weight d = x->w - wt(at(j), at(j + 1));
                    if (!accept(d))
                        return 1;
                    swap_blocks(lo, j + 1, k); // p_{j+1}..p_k, p_lo..p_j
                    cur += d;
                    return 2;
                }
                const Vertex b = at(i + 1);
                const Arc* y = pick_on_path(g_.in(b), lo, i - 1); // p_j -> p_{i+1}
                if (y == nullptr)
                    continue;
                any = true;
                const std::int64_t j = pos[static_cast<std::size_t>(y->v)];
                const Weight d = x->w + y->w - wt(at(j), at(j + 1)) - wt(x->v, b);
                if (!accept(d))
                    return 1;
                swap_blocks(lo, j + 1, i); // p_{j+1}..p_i, p_lo..p_j
                cur += d;
                return 2;
            }
            return any ? 1 : 0;
        };

        const std::int64_t sweep_every = std::max<std::int64_t>(32, N / 64);
        std::int64_t rotations = 0;
        std::int64_t dead = 0;
        auto note = [&] {
            if (cur > best_val)
            {
                best_val = cur;
                best_stale = true;
                since = 0;
                record(cur);
            }
        };
        while (!deadline_.expired() && since < opt_.re_max)
        {
            while (extend(0) || extend(1))
                note();
            if (rotations % sweep_every == 0 && insert_sweep())
            {
                note();
                ++rotations;
                continue;
            }
            if (best_stale) // cur == best_val here: nothing changed the path since the improvement was noted
            {
                best = snapshot();
                best_stale = false;
            }
            const int r = rotate();
            if (r == 0)
            {
                if (++dead > 64) // no rotation at either end, repeatedly: stuck
                    break;
            }
            else
                dead = 0;
            ++rotations;
            ++since;
            if (r == 2)
                ++res_.open.openings;
            note();
        }
        if (best_stale)
            best = snapshot();
        for (std::int64_t i = lo; i < hi; ++i)
            pos[static_cast<std::size_t>(at(i))] = -1;
        offer(best, path_value(best));
        return best;
    }

    std::vector<Vertex> pto_search(const SearchOrders& so, const std::vector<Vertex>& start, StopRule stop)
    {
        ++res_.pto_searches;
        PseudoTopoOrder t(g_, scc_, so.in_adj, so.out_adj, source_);
        t.incremental = opt_.pto_incremental;
        t.randomize(rng_);
        t.impose(start);
        Weight cur = t.value();
        record(cur);
        Path best_seen = t.best_path(); // with free_first the DP value can decrease
        const bool can_open = opt_.pto_mode == PtoMode::Reimpose || t.has_openable_block(opt_.opener);
        Stopwatch since;
        std::int64_t passes_since = 0;
        std::int64_t sideways_since = 0;
        while (can_open && !deadline_.expired())
        {
            if (stop.seconds_without_improvement > 0 && since.seconds() >= stop.seconds_without_improvement)
                break;
            if (stop.steps_without_improvement > 0 && passes_since >= stop.steps_without_improvement)
                break;
            bool improved = false;
            if (opt_.pto_mode == PtoMode::Open)
                improved = t.open_pass(opt_.opener, rng_, deadline_, res_.open);
            else
            {
                auto p = t.best_path().vertices;
                t.randomize(rng_);
                t.impose(p);
                ++res_.open.passes;
                improved = t.value() > cur;
            }
            if (!improved && res_.open.last_pass_sideways)
            {
                if (++sideways_since >= opt_.sideways_max)
                    break;
                continue; // the path changed: start a new pass without counting a failed one
            }
            ++passes_since;
            if (improved)
            {
                sideways_since = 0;
                cur = t.value();
                record(cur);
                since.reset();
                passes_since = 0;
                if (cur > best_seen.value)
                    best_seen = t.best_path();
            }
            else if (opt_.opener.free_first)
                cur = t.value(); // 2018: the next pass compares with the current (possibly lower) value
        }
        auto bp = t.best_path();
        if (bp.value < best_seen.value)
            bp = best_seen;
        offer(bp.vertices, bp.value);
        return bp.vertices;
    }

    Params next_params(int i)
    {
        if (opt_.params == "2018")
            return params_2018(i, rng_);
        if (opt_.params == "fixed")
            return params_2018(0, rng_);
        if (opt_.params == "random")
            return params_2018(2, rng_);
        throw std::invalid_argument("bad params mode: " + opt_.params);
    }

    // ---- 2018 schedule
    void classic()
    {
        std::vector<Vertex> best;
        Weight bv = kNegInf;
        SearchOrders so;
        auto consider = [&](std::vector<Vertex> p) {
            const Weight v = path_value(p);
            if (!p.empty() && v > bv)
            {
                bv = v;
                best = std::move(p);
            }
        };
        for (int i = 0; i < opt_.param_restarts && !deadline_.expired(); ++i)
        {
            ++res_.restarts;
            so = make_orders(g_, scc_, next_params(i), opt_.ordering, rng_);
            auto f = dfs_forward_full(so);
            if (opt_.pto && opt_.pto_each_dfs && !deadline_.expired())
                f = pto_search(so, f, opt_.pto_stop);
            consider(std::move(f));
            if (opt_.backward && source_ == kNoVertex && !deadline_.expired())
            {
                auto b = dfs_backward_full(so);
                if (!b.empty() && opt_.pto && opt_.pto_each_dfs && !deadline_.expired())
                    b = pto_search(so, b, opt_.pto_stop);
                consider(std::move(b));
            }
        }
        if (opt_.pto && !best.empty() && !deadline_.expired())
            consider(pto_search(so, best, opt_.pto_stop));
    }

    // ---- modern anytime schedule: iterated local search around the PTO neighbourhood
    // starting path from opt_.init_path (original vertex ids); empty if it is not a valid simple path of g_
    std::vector<Vertex> load_init_path() const
    {
        std::ifstream in(opt_.init_path);
        if (!in)
            throw std::invalid_argument("cannot read init_path " + opt_.init_path);
        std::map<long long, Vertex> new_of_old;
        for (Vertex v = 0; v < g_.num_vertices(); ++v)
            new_of_old[static_cast<long long>(old_of_new_[static_cast<std::size_t>(v)])] = v;
        std::vector<Vertex> p;
        long long x = 0;
        while (in >> x)
        {
            auto it = new_of_old.find(x);
            if (it == new_of_old.end())
                return {};
            p.push_back(it->second);
        }
        std::vector<char> seen(static_cast<std::size_t>(g_.num_vertices()), 0);
        for (std::size_t i = 0; i < p.size(); ++i)
        {
            if (seen[static_cast<std::size_t>(p[i])] || (i > 0 && !g_.arc_weight(p[i - 1], p[i])))
                return {};
            seen[static_cast<std::size_t>(p[i])] = 1;
        }
        if (source_ != kNoVertex && (p.empty() || p.front() != source_))
            return {};
        return p;
    }

    // ---- assignment-relaxation opening (ap.hpp): bound, patched path, early stop at the bound
    bool is_symmetric_trap() const { return symmetric_trap(*prep_, opt_); }

    bool should_skip_ap_static() const
    {
        if (!opt_.ap_init || opt_.ap_mode == "off")
            return true;
        if (opt_.ap_mode == "auto")
            return is_symmetric_trap() && g_.num_edges() >= opt_.ap_skip_min_edges;
        return false;
    }

    Deadline stage_deadline(double frac) const
    {
        if (opt_.time_limit <= 0 || frac <= 0 || frac >= 1.0)
            return deadline_;
        const double rem = std::max(0.0, opt_.time_limit - clock_.seconds());
        const double cap = std::min(rem, frac * opt_.time_limit);
        Deadline d = Deadline::in(cap);
        d.flag = deadline_.flag;
        return d;
    }

    std::vector<Vertex> ap_opening()
    {
        auto& rep = res_.ap;
        if (should_skip_ap_static())
        {
            rep.skipped = opt_.ap_init;
            return {};
        }
        rep.ran = true;
        ApProbeLimits lim;
        lim.hard = deadline_;
        // probe mode, non-symmetric graph: commit to the auction (run it to the end, as preset ap_pto) if it would finish
        // within ap_commit_frac * T even at the pessimistic cost of ap_arc_seconds per arc
        rep.committed = opt_.ap_mode == "probe" && opt_.time_limit > 0 && !is_symmetric_trap() && opt_.ap_arc_seconds > 0
                        && opt_.ap_arc_seconds * static_cast<double>(g_.num_edges()) <= opt_.ap_commit_frac * opt_.time_limit;
        if (rep.committed)
        {
            // no limit but the time limit
        }
        else if (opt_.ap_mode == "probe" && opt_.time_limit > 0)
        {
            const double rem = std::max(0.0, opt_.time_limit - clock_.seconds());
            lim.bail_after_probe = is_symmetric_trap();
            const double frac = lim.bail_after_probe ? opt_.ap_sym_frac : opt_.ap_probe_frac;
            const double psec = std::min(rem, std::max(0.002, frac * opt_.time_limit));
            lim.probe = Deadline::in(psec);
            lim.probe_seconds = psec;
            if (opt_.ap_time_frac > 0 && opt_.ap_time_frac < 1.0)
            {
                lim.soft_seconds = std::min(rem, opt_.ap_time_frac * opt_.time_limit);
                lim.final_phase = Deadline::in(std::min(rem, std::min(0.70, opt_.ap_time_frac + 0.25) * opt_.time_limit));
            }
        }
        else if (opt_.ap_time_frac > 0 && opt_.ap_time_frac < 1.0 && opt_.time_limit > 0)
        {
            lim.hard = stage_deadline(opt_.ap_time_frac);
        }
        Stopwatch sw;
        const ApSolution ap = solve_ap_probed(g_, source_, lim);
        rep.ap_seconds = sw.seconds();
        rep.solved = ap.solved;
        rep.skipped = ap.aborted_probe;
        rep.bids = ap.bids;
        rep.phases = ap.phases;
        if (!ap.solved)
            return {};
        rep.certified = ap.certified;
        rep.bound = ap.bound;
        rep.bound_global = bound_global_;
        rep.path_vertices = ap.path.size();
        rep.cycles = ap.cycles.size();
        for (const auto& c : ap.cycles)
            rep.cycle_vertices += c.size();
        if (ap.certified && bound_global_)
        {
            bound_ = ap.bound;
            if (sh_ != nullptr)
                sh_->set_bound(ap.bound);
        }
        Stopwatch sp;
        auto p = patch_ap(g_, ap, source_, &rep.patch);
        rep.patch_seconds = sp.seconds();
        rep.patched = path_value(p);
        offer(p, rep.patched);
        return p;
    }

    std::vector<Vertex> perturbed_ap_escape(int attempt, double budget_sec)
    {
        static constexpr double kNoises[] = {0.0, 0.05, 0.0, 0.12, 0.25};
        const double noise = kNoises[static_cast<std::size_t>(attempt) % 5];
        ApProbeLimits lim;
        lim.hard = opt_.time_limit > 0 ? Deadline::in(std::min(budget_sec, std::max(0.0, opt_.time_limit - clock_.seconds()))) : deadline_;
        Stopwatch sw;
        const ApSolution ap = solve_ap_probed(g_, source_, lim, &rng_, noise);
        ap_restart_seconds_ += sw.seconds();
        if (!ap.solved)
            return {};
        ++res_.ap.restarts;
        Stopwatch sp;
        auto p = patch_ap(g_, ap, source_);
        ap_restart_seconds_ += sp.seconds();
        const Weight pv = path_value(p);
        if (pv > best_path_value_)
            ++res_.ap.restart_improvements;
        offer(p, pv);
        return p;
    }

    [[nodiscard]] bool proven_optimal() const
    {
        return best_path_value_ >= bound_ || (sh_ != nullptr && sh_->stop.load(std::memory_order_relaxed));
    }

    void ils()
    {
        std::vector<Vertex> ap_path;
        if (opt_.ap_init && !opt_.dfs_first)
        {
            ap_path = ap_opening();
            if (proven_optimal())
                return;
        }
        SearchOrders so = make_orders(g_, scc_, next_params(0), opt_.ordering, rng_);
        const Deadline dfs_dl = opt_.dfs_first ? stage_deadline(opt_.dfs_time_frac) : deadline_;
        std::vector<Vertex> cur = dfs_forward_full(so, dfs_dl);
        if (source_ == kNoVertex && opt_.backward && !dfs_dl.expired() && !deadline_.expired())
        {
            auto b = dfs_backward_full(so, dfs_dl);
            if (path_value(b) > path_value(cur))
                cur = std::move(b);
        }
        const bool dfs_was_capped = opt_.dfs_first && dfs_dl.expired() && !deadline_.expired();
        if (opt_.ap_init && opt_.dfs_first && !deadline_.expired())
        {
            ap_path = ap_opening();
            if (proven_optimal())
                return;
        }
        if (!opt_.init_path.empty())
        {
            auto ip = load_init_path();
            if (!ip.empty() && path_value(ip) > path_value(cur))
                cur = std::move(ip);
        }
        const bool use_ap_seed = !ap_path.empty() && path_value(ap_path) > path_value(cur);
        if (use_ap_seed)
        {
            cur = std::move(ap_path);
        }
        else if (dfs_was_capped && !deadline_.expired())
        {
            const Deadline ext_dl = stage_deadline(0.25);
            auto f2 = dfs_forward_full(so, ext_dl);
            if (path_value(f2) > path_value(cur))
                cur = std::move(f2);
            if (source_ == kNoVertex && opt_.backward && !ext_dl.expired() && !deadline_.expired())
            {
                auto b2 = dfs_backward_full(so, ext_dl);
                if (path_value(b2) > path_value(cur))
                    cur = std::move(b2);
            }
        }
        offer(cur, path_value(cur));
        if (proven_optimal())
            return;
        if (opt_.pto && !deadline_.expired())
            cur = local_search(so, cur);
        if (sh_ != nullptr)
            sh_->ready.store(true); // helpers may start
        ils_loop(so, std::move(cur));
    }

    // parallel solve: a helper starts from the shared incumbent once worker 0 has finished its first local search
    void helper_ils()
    {
        SearchOrders so = make_orders(g_, scc_, next_params(0), opt_.ordering, rng_);
        while (!sh_->ready.load() && !deadline_.expired())
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        if (deadline_.expired())
            return;
        ils_loop(so, sh_->get());
    }

    void ils_loop(SearchOrders& so, std::vector<Vertex> cur)
    {
        Weight cv = path_value(cur);
        StopRule ils_dfs = opt_.dfs_stop;
        if (opt_.ils_dfs_steps > 0)
            ils_dfs = {0, opt_.ils_dfs_steps};

        const double first_ap_cost = res_.ap.ap_seconds + res_.ap.patch_seconds;
        const bool ap_useful = res_.ap.solved && !is_symmetric_trap()
                               && (res_.ap.patched >= best_path_value_ / 4 || has_negative_);
        int stagnant_rounds = 0;
        int ap_escape_count = 0;
        int round = 1;
        while (!deadline_.expired() && !proven_optimal() && (opt_.ils_rounds == 0 || round <= opt_.ils_rounds))
        {
            const Weight prev_global_best = best_path_value_;
            ++res_.restarts;
            if (opt_.param_restarts > 1 && round % 4 == 0)
                so = make_orders(g_, scc_, next_params(round), opt_.ordering, rng_);
            ++round;

            const double elapsed = clock_.seconds();
            const double rem_sec = opt_.time_limit > 0 ? std::max(0.0, opt_.time_limit - elapsed) : 1e9;
            const bool try_ap_escape = opt_.ap_restarts && ap_useful && stagnant_rounds >= 3 && (stagnant_rounds % 3 == 0)
                                       && ap_restart_seconds_ < 0.20 * std::max(0.05, elapsed)
                                       && (opt_.time_limit <= 0 || first_ap_cost < 0.05 * rem_sec);

            std::vector<Vertex> p;
            if (try_ap_escape)
            {
                p = perturbed_ap_escape(ap_escape_count++, std::max(0.02, 2.5 * first_ap_cost));
                if (proven_optimal())
                    return;
            }
            if (p.empty())
            {
                // Multi-scale perturbation when escalate_ils is active
                static constexpr double kKeepSchedule[] = {0.50, 0.75, 0.30, 0.85, 0.15};
                const double keep_frac = (opt_.escalate_ils && stagnant_rounds > 0)
                                             ? kKeepSchedule[static_cast<std::size_t>(stagnant_rounds) % 5]
                                             : opt_.ils_keep_fraction;
                const bool fresh_restart = opt_.escalate_ils && stagnant_rounds >= 5 && (stagnant_rounds % 5 == 0);
                if (fresh_restart)
                {
                    p = dfs_forward_full(so);
                    if (source_ == kNoVertex && opt_.backward && !deadline_.expired())
                    {
                        auto b = dfs_backward_full(so);
                        if (path_value(b) > path_value(p))
                            p = std::move(b);
                    }
                }
                else
                {
                    p = cur;
                    const auto k = p.size();
                    if (k >= 4)
                    {
                        auto keep = std::max<std::size_t>(2, static_cast<std::size_t>(keep_frac * static_cast<double>(k)));
                        std::size_t off = 0;
                        if (source_ == kNoVertex)
                            off = rng_.below(k - keep + 1);
                        p.assign(cur.begin() + static_cast<std::ptrdiff_t>(off),
                                 cur.begin() + static_cast<std::ptrdiff_t>(off + keep));
                    }
                    p = dfs_forward(so, p, ils_dfs);
                    if (source_ == kNoVertex && !deadline_.expired())
                        p = dfs_backward(so, p, ils_dfs);
                }
            }
            if (opt_.pto && !deadline_.expired())
                p = local_search(so, p);
            const Weight pv = path_value(p);
            if (pv >= cv)
            {
                cv = pv;
                cur = std::move(p);
            }
            if (best_path_value_ > prev_global_best)
            {
                stagnant_rounds = 0;
                cur = best_;
                cv = best_path_value_;
            }
            else
            {
                ++stagnant_rounds;
            }
            // parallel solve: a worker continues from the shared incumbent if it is heavier (share_after < 0: after
            // every round; k > 0: after k rounds without improvement)
            if (sh_ != nullptr && opt_.share_after != 0 && (opt_.share_after < 0 || stagnant_rounds >= opt_.share_after)
                && sh_->value.load(std::memory_order_relaxed) > cv)
            {
                cur = sh_->get();
                cv = path_value(cur);
                if (opt_.share_reset)
                    stagnant_rounds = 0;
            }
        }
    }


    // ---- GAMM: the mutation-based genetic algorithm of Portugal, Antunes and Rocha (2010),
    // re-implemented from the paper's description and adapted to digraphs (see code/README.md).
    struct Individual
    {
        std::vector<Vertex> p;
        Weight value;
    };

    // degree-biased random extension (Portugal et al.: next vertex chosen with probability
    // proportional to its degree); forward uses out-arcs/out-degree, backward in-arcs/in-degree.
    Weight extend_random(std::vector<Vertex>& seq, std::vector<char>& used, bool forward, Vertex forbid)
    {
        Weight gained = 0;
        std::vector<std::pair<Vertex, Weight>> cand;
        std::vector<double> wts;
        while (true)
        {
            const Vertex u = seq.back();
            cand.clear();
            wts.clear();
            double total = 0;
            for (const auto& a : forward ? g_.out(u) : g_.in(u))
            {
                if (used[static_cast<std::size_t>(a.v)] || a.v == forbid)
                    continue;
                const double d = static_cast<double>(forward ? g_.outdegree(a.v) : g_.indegree(a.v));
                cand.emplace_back(a.v, a.w);
                wts.push_back(std::max(d, 0.5));
                total += wts.back();
            }
            forbid = kNoVertex;
            if (cand.empty())
                return gained;
            double r = rng_.uniform01() * total;
            std::size_t k = 0;
            while (k + 1 < cand.size() && r >= wts[k])
                r -= wts[k++];
            seq.push_back(cand[k].first);
            used[static_cast<std::size_t>(cand[k].first)] = 1;
            gained += cand[k].second;
        }
    }

    Individual random_individual(std::vector<char>& used)
    {
        const Vertex s = source_ != kNoVertex ? source_ : random_vertex();
        std::vector<Vertex> f{s};
        used[static_cast<std::size_t>(s)] = 1;
        Weight v = extend_random(f, used, true, kNoVertex);
        if (source_ == kNoVertex)
        {
            std::vector<Vertex> b{s};
            v += extend_random(b, used, false, kNoVertex);
            std::vector<Vertex> p(b.rbegin(), b.rend());
            p.insert(p.end(), f.begin() + 1, f.end());
            f = std::move(p);
        }
        for (Vertex x : f)
            used[static_cast<std::size_t>(x)] = 0;
        return {std::move(f), v};
    }

    // mutation: keep the path up to the cut vertex and regrow from it avoiding the old successor
    bool mutate(const Individual& in, std::size_t pressure, bool at_end, Individual& out, std::vector<char>& used)
    {
        const std::size_t k = in.p.size();
        if (k < 2)
            return false;
        std::size_t back = std::min<std::size_t>(pressure, (k - 1) / 2 + 1);
        std::vector<Vertex> seq;
        Vertex forbid = kNoVertex;
        if (at_end)
        {
            const std::size_t cut = k - 1 - std::min(back, k - 1); // keep p[0..cut]
            seq.assign(in.p.begin(), in.p.begin() + static_cast<std::ptrdiff_t>(cut + 1));
            forbid = in.p[cut + 1];
        }
        else
        {
            const std::size_t cut = std::min(back, k - 1); // keep p[cut..k)
            seq.assign(in.p.rbegin(), in.p.rbegin() + static_cast<std::ptrdiff_t>(k - cut));
            forbid = in.p[cut - 1];
        }
        for (Vertex x : seq)
            used[static_cast<std::size_t>(x)] = 1;
        extend_random(seq, used, at_end, forbid);
        for (Vertex x : seq)
            used[static_cast<std::size_t>(x)] = 0;
        if (!at_end)
            std::ranges::reverse(seq);
        if (seq == in.p)
            return false;
        out.p = std::move(seq);
        out.value = path_value(out.p);
        return true;
    }

    void gamm()
    {
        const std::size_t pop = static_cast<std::size_t>(std::max(4, opt_.ga_population));
        const std::size_t elite = std::max<std::size_t>(1, static_cast<std::size_t>(opt_.ga_elite * static_cast<double>(pop)));
        std::vector<char> used(static_cast<std::size_t>(g_.num_vertices()), 0);
        while (!deadline_.expired())
        {
            ++res_.restarts;
            std::vector<Individual> popu;
            for (std::size_t i = 0; i < pop && !deadline_.expired(); ++i)
            {
                popu.push_back(random_individual(used));
                offer(popu.back().p, popu.back().value);
            }
            Weight best = kNegInf;
            for (const auto& x : popu)
                best = std::max(best, x.value);
            std::size_t pressure = 1;
            int stagnation = 0;
            while (stagnation < opt_.ga_stagnation && !deadline_.expired())
            {
                std::vector<Individual> pool = popu;
                std::size_t successes = 0;
                for (const auto& x : popu)
                {
                    if (deadline_.expired())
                        break;
                    Individual c;
                    for (int side = 0; side < (source_ == kNoVertex ? 2 : 1); ++side)
                        if (mutate(x, pressure, side == 0, c, used))
                        {
                            ++successes;
                            offer(c.p, c.value);
                            pool.push_back(std::move(c));
                        }
                }
                // remove duplicates, elitism, roulette wheel on the rest
                std::ranges::sort(pool, [](const Individual& a, const Individual& b) {
                    return a.value != b.value ? a.value > b.value : a.p < b.p;
                });
                pool.erase(std::unique(pool.begin(), pool.end(), [](const Individual& a, const Individual& b) { return a.p == b.p; }),
                           pool.end());
                std::vector<Individual> next(pool.begin(), pool.begin() + static_cast<std::ptrdiff_t>(std::min(elite, pool.size())));
                std::vector<std::size_t> rest;
                for (std::size_t i = next.size(); i < pool.size(); ++i)
                    rest.push_back(i);
                const Weight minv = pool.empty() ? 0 : pool.back().value;
                while (next.size() < pop && !rest.empty())
                {
                    double total = 0;
                    for (auto i : rest)
                        total += static_cast<double>(pool[i].value - minv + 1);
                    double r = rng_.uniform01() * total;
                    std::size_t k = 0;
                    while (k + 1 < rest.size() && r >= static_cast<double>(pool[rest[k]].value - minv + 1))
                        r -= static_cast<double>(pool[rest[k++]].value - minv + 1);
                    next.push_back(std::move(pool[rest[k]]));
                    rest.erase(rest.begin() + static_cast<std::ptrdiff_t>(k));
                }
                popu = std::move(next);
                const Weight nb = popu.empty() ? kNegInf : popu.front().value;
                if (nb > best)
                {
                    best = nb;
                    stagnation = 0;
                }
                else
                {
                    ++stagnation;
                    ++pressure;
                }
                if (successes == 0)
                    pressure = 1;
            }
        }
    }

    // ---- baselines
    void rdfs()
    {
        OrderedAdjacency adj = plain_out_adjacency(g_);
        const std::int64_t steps = opt_.rdfs_steps > 0 ? opt_.rdfs_steps : 10LL * g_.num_vertices();
        InPlaceDfs d(g_.num_vertices(), adj);
        while (!deadline_.expired())
        {
            ++res_.restarts;
            for (Vertex v = 0; v < g_.num_vertices(); ++v)
            {
                auto first = adj.arcs.begin() + static_cast<std::ptrdiff_t>(adj.off[static_cast<std::size_t>(v)]);
                auto last = adj.arcs.begin() + static_cast<std::ptrdiff_t>(adj.off[static_cast<std::size_t>(v) + 1]);
                rng_.shuffle(first, last);
            }
            const Vertex s = source_ != kNoVertex ? source_ : random_vertex();
            d.reset({s});
            d.greedy_extend();
            auto p = d.run({0, steps}, deadline_, res_.dfs, sink());
            offer(p, path_value(p));
        }
    }

    void greedy()
    {
        const Vertex n = g_.num_vertices();
        std::vector<char> used(static_cast<std::size_t>(n), 0);
        std::vector<Vertex> fwd;
        std::vector<Vertex> bwd;
        const bool unit = g_.is_unit_weight();
        auto free_out = [&](Vertex v) {
            int c = 0;
            for (const auto& a : g_.out(v))
                c += used[static_cast<std::size_t>(a.v)] ? 0 : 1;
            return c;
        };
        auto free_in = [&](Vertex v) {
            int c = 0;
            for (const auto& a : g_.in(v))
                c += used[static_cast<std::size_t>(a.v)] ? 0 : 1;
            return c;
        };
        while (!deadline_.expired())
        {
            ++res_.restarts;
            const Vertex s = source_ != kNoVertex ? source_ : random_vertex();
            fwd.assign(1, s);
            bwd.clear();
            used[static_cast<std::size_t>(s)] = 1;
            Weight val = 0;
            // extend the tail, then the head; Warnsdorff rule (fewest free continuations),
            // heaviest arc first on weighted graphs; ties uniformly at random
            for (int dir = 0; dir < (source_ == kNoVertex ? 2 : 1); ++dir)
                while (true)
                {
                    const Vertex end = dir == 0 ? fwd.back() : (bwd.empty() ? fwd.front() : bwd.back());
                    auto arcs = dir == 0 ? g_.out(end) : g_.in(end);
                    Vertex pick = kNoVertex;
                    Weight pw = 0;
                    long long best_key = 0;
                    std::uint64_t ties = 0;
                    for (const auto& a : arcs)
                    {
                        if (used[static_cast<std::size_t>(a.v)])
                            continue;
                        // dead ends (no free continuation) are taken only as a last resort
                        long long deg = dir == 0 ? free_out(a.v) : free_in(a.v);
                        if (deg == 0)
                            deg = 1LL << 40;
                        const long long key = unit ? deg : -a.w * (1LL << 42) + deg;
                        if (pick == kNoVertex || key < best_key)
                        {
                            pick = a.v;
                            pw = a.w;
                            best_key = key;
                            ties = 1;
                        }
                        else if (key == best_key && rng_.below(++ties) == 0)
                        {
                            pick = a.v;
                            pw = a.w;
                        }
                    }
                    if (pick == kNoVertex)
                        break;
                    used[static_cast<std::size_t>(pick)] = 1;
                    val += pw;
                    (dir == 0 ? fwd : bwd).push_back(pick);
                }
            std::vector<Vertex> p(bwd.rbegin(), bwd.rend());
            p.insert(p.end(), fwd.begin(), fwd.end());
            for (Vertex v : p)
                used[static_cast<std::size_t>(v)] = 0;
            offer(p, val);
        }
    }

    const SolverOptions& opt_;
    Rng rng_;
    Stopwatch clock_;
    Deadline deadline_;
    std::shared_ptr<const Prepared> prep_;
    Shared* sh_ = nullptr; // parallel solve: the shared incumbent
    const Digraph& g_;
    const std::vector<Vertex>& old_of_new_;
    const Vertex source_;
    const SccInfo& scc_;
    const double sym_ratio_;
    const bool has_negative_;
    const bool bound_global_;
    double ap_restart_seconds_ = 0;
    SolveResult res_;
    std::vector<Vertex> best_;
    std::vector<Vertex> rot_buf_;        // rot_search, re_search
    std::vector<std::int64_t> rot_pos_; // rot_search, re_search
    std::vector<Vertex> re_tmp_;         // re_search
    int fully_symmetric_ = -1;           // fully_symmetric(): -1 not computed yet
    std::vector<std::vector<Arc>> cand_out_; // xopt_polish: heaviest out-arcs per vertex
    std::vector<std::vector<Arc>> cand_in_;  // xopt_polish: heaviest in-arcs per vertex
    std::vector<std::int64_t> xpos_;         // xopt_polish
    std::vector<Vertex> lk_tour_;            // lk_search
    Weight lk_maxabs_ = -1;                  // lk_search: largest |arc weight| (< 0: not computed yet)
    std::vector<std::int64_t> lk_pos_;       // lk_search
    double mean_pos_w_ = -1;             // mean_positive_weight(): < 0 not computed yet
    Weight best_value_ = kNegInf;
    Weight best_path_value_ = kNegInf;
    Weight bound_ = std::numeric_limits<Weight>::max(); // certified upper bound of the whole problem
};

// Parallel solve. Worker 0 runs the sequential schedule of `opt`. Helpers (ls_threads) join once its first local search
// has ended and run iterated-local-search rounds from the shared incumbent with other seeds. On small directed graphs
// CP-SAT (if compiled in) runs alongside from the start, without a hint: on such graphs it is the strongest method given
// enough time, and in our experiments a hint from the local search often made it worse. Every worker offers its paths
// to the shared incumbent and continues from it when it is heavier (share_after).
SolveResult solve_portfolio(const Digraph& input, const SolverOptions& opt, int nthreads)
{
    const Stopwatch clock;
    Shared sh(clock);
    Deadline dl = Deadline::in(opt.time_limit);
    dl.flag = &sh.stop;
    auto prep = std::make_shared<const Prepared>(prepare(input, opt));
    const Prepared& P = *prep;
    const double prep_seconds = clock.seconds();

    bool use_cp = false;
    bool cp_probation = false; // CP-SAT must earn its threads by time cpsat_probation * T (symmetric graphs)
    if (opt.cpsat == "on")
    {
        if (!cpsat_available())
            throw std::invalid_argument("cpsat=on, but this build of lsp has no CP-SAT");
        use_cp = P.g.num_vertices() > 0;
    }
    else if (opt.cpsat == "auto")
    {
        // small graphs only. On symmetric graphs CP-SAT is hopeless on grids and geometric graphs but the strongest
        // method on sparse random ones, so there it runs on probation: if by cpsat_probation * T its best path is
        // below cpsat_probation_ratio times the shared incumbent, it stops and its threads become helpers
        const bool small = cpsat_available() && P.g.num_vertices() > 0 && P.g.num_vertices() <= opt.cpsat_max_n
                           && P.g.num_edges() <= opt.cpsat_max_m;
        const bool sym = P.sym_ratio >= opt.ap_sym_threshold;
        use_cp = small && (!sym || (opt.cpsat_probation > 0 && opt.time_limit > 0));
        cp_probation = use_cp && sym;
    }
    int cpw = 0;
    if (use_cp)
        cpw = std::clamp(opt.cpsat_workers > 0 ? opt.cpsat_workers : std::min(16, nthreads - 1), 1, nthreads - 1);
    const int ls = std::min(nthreads - cpw, opt.ls_threads > 0 ? opt.ls_threads : nthreads);

    // worker 0 runs the sequential schedule; the helpers wait until its first local search on the starting path has
    // ended, then run more rounds of the iterated local search from the shared incumbent with their own seeds
    std::vector<SolverOptions> wo(static_cast<std::size_t>(ls), opt);
    std::vector<std::string> roles(static_cast<std::size_t>(ls), "main");
    for (int k = 1; k < ls; ++k)
    {
        auto& o = wo[static_cast<std::size_t>(k)];
        o.seed = opt.seed + 1000003ULL * static_cast<std::uint64_t>(k);
        o.ap_init = false;
        o.ap_mode = "off";
        o.ap_restarts = false;
        o.helper = true;
        roles[static_cast<std::size_t>(k)] = "helper";
    }

    std::vector<SolveResult> results(static_cast<std::size_t>(ls));
    std::vector<std::exception_ptr> errors(static_cast<std::size_t>(ls) + 2);
    CpsatResult cpres;
    std::atomic<bool> cp_stop{false};      // CP-SAT's own stop flag (probation)
    std::atomic<bool> cp_done{false};
    std::atomic<Weight> cp_best{kNegInf};
    std::atomic<bool> cp_dismissed{false};
    {
        std::vector<std::jthread> threads;
        for (int k = 0; k < ls; ++k)
            threads.emplace_back([&, k] {
                try
                {
                    Solver s(prep, wo[static_cast<std::size_t>(k)], &sh, clock, dl);
                    results[static_cast<std::size_t>(k)] = s.run();
                }
                catch (...)
                {
                    errors[static_cast<std::size_t>(k)] = std::current_exception();
                    sh.stop.store(true);
                }
            });
        if (use_cp)
            threads.emplace_back([&] {
                try
                {
                    const double rest = opt.time_limit > 0 ? std::max(0.01, opt.time_limit - clock.seconds()) : 0.0;
                    cpres = solve_cpsat(P.g, P.source, cpw, rest, opt.seed, cp_probation ? &cp_stop : &sh.stop,
                                        [&](const std::vector<Vertex>& p, Weight v) {
                                            Weight b = cp_best.load();
                                            while (v > b && !cp_best.compare_exchange_weak(b, v))
                                            {
                                            }
                                            sh.offer(p, v);
                                        });
                    if (cpres.bound_valid && P.bound_global && !cp_dismissed.load())
                        sh.set_bound(cpres.bound);
                }
                catch (...)
                {
                    errors[static_cast<std::size_t>(ls)] = std::current_exception();
                }
                cp_done.store(true);
            });
        if (cp_probation)
            threads.emplace_back([&] { // monitor: passes the global stop on to CP-SAT and judges it at the checkpoint
                try
                {
                    std::vector<std::jthread> extra; // helpers that take over CP-SAT's threads
                    const double checkpoint = opt.cpsat_probation * opt.time_limit;
                    bool judged = false;
                    while (!cp_done.load())
                    {
                        if (sh.stop.load())
                            cp_stop.store(true);
                        if (!judged && clock.seconds() >= checkpoint)
                        {
                            judged = true;
                            const Weight inc = sh.value.load();
                            const Weight cb = cp_best.load();
                            if (inc > 0 && static_cast<double>(cb) < opt.cpsat_probation_ratio * static_cast<double>(inc))
                            {
                                cp_dismissed.store(true);
                                cp_stop.store(true);
                                for (int k = 0; k < cpw; ++k)
                                {
                                    SolverOptions o = opt;
                                    o.seed = opt.seed + 1000003ULL * static_cast<std::uint64_t>(ls + k);
                                    o.ap_init = false;
                                    o.ap_mode = "off";
                                    o.ap_restarts = false;
                                    o.helper = true;
                                    extra.emplace_back([&sh, &clock, &dl, prep, o] {
                                        try
                                        {
                                            Solver s(prep, o, &sh, clock, dl);
                                            s.run();
                                        }
                                        catch (...)
                                        {
                                            sh.stop.store(true);
                                        }
                                    });
                                }
                            }
                        }
                        std::this_thread::sleep_for(std::chrono::milliseconds(5));
                    }
                }
                catch (...)
                {
                    errors.back() = std::current_exception();
                }
            });
    }
    for (const auto& e : errors)
        if (e)
            std::rethrow_exception(e);

    SolveResult res = std::move(results[0]);
    for (const auto& r : results)
        res.worker_best.push_back(r.best.value);
    res.worker_roles = roles;
    const std::vector<Vertex> best = sh.get();
    if (!best.empty())
    {
        res.best.vertices.clear();
        for (Vertex v : best)
            res.best.vertices.push_back(P.old_of_new[static_cast<std::size_t>(v)]);
        res.best.value = sh.value.load();
    }
    {
        const std::lock_guard lk(sh.mu);
        res.trajectory = sh.trajectory;
    }
    res.preprocess_seconds = prep_seconds;
    res.proven_optimal = sh.value.load() >= sh.bound.load();
    res.threads = nthreads;
    res.ls_workers = ls;
    res.cpsat = cpres;
    res.cpsat_workers = cpw;
    res.cpsat_dismissed = cp_dismissed.load();
    res.total_seconds = clock.seconds();
    return res;
}

} // namespace

int resolved_threads(const SolverOptions& opt)
{
    if (opt.threads > 0)
        return opt.threads;
    return std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
}

SolveResult solve(const Digraph& g, const SolverOptions& opt)
{
    const int nthreads = opt.method == "ils" ? resolved_threads(opt) : 1;
    if (nthreads <= 1)
    {
        Solver s(g, opt);
        return s.run();
    }
    return solve_portfolio(g, opt, nthreads);
}

} // namespace lsp
