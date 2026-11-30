#include "lsp/solver.hpp"

#include <atomic>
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
        if (value != "pto" && value != "rot")
            throw std::invalid_argument("bad local_search (expected pto|rot): " + value);
        local_search = value;
    }
    else if (key == "rot_max")
        rot_max = i64();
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
        return pto_search(so, start, opt_.pto_stop);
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
    std::vector<Vertex> rot_buf_;        // rot_search
    std::vector<std::int64_t> rot_pos_; // rot_search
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
    if (opt.cpsat == "on")
    {
        if (!cpsat_available())
            throw std::invalid_argument("cpsat=on, but this build of lsp has no CP-SAT");
        use_cp = P.g.num_vertices() > 0;
    }
    else if (opt.cpsat == "auto") // on symmetric graphs CP-SAT is hopeless, rooted or not, with or without negative weights
        use_cp = cpsat_available() && P.g.num_vertices() > 0 && P.g.num_vertices() <= opt.cpsat_max_n
                 && P.g.num_edges() <= opt.cpsat_max_m && P.sym_ratio < opt.ap_sym_threshold;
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
    std::vector<std::exception_ptr> errors(static_cast<std::size_t>(ls) + 1);
    CpsatResult cpres;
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
                    cpres = solve_cpsat(P.g, P.source, cpw, rest, opt.seed, &sh.stop,
                                        [&](const std::vector<Vertex>& p, Weight v) { sh.offer(p, v); });
                    if (cpres.bound_valid && P.bound_global)
                        sh.set_bound(cpres.bound);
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
