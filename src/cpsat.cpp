#include "lsp/cpsat.hpp"

#include <stdexcept>

#ifdef LSP_HAVE_CPSAT
#include "lsp/core.hpp"

#include "ortools/base/version.h"
#include "ortools/sat/cp_model.h"
#include "ortools/sat/cp_model.pb.h"
#include "ortools/sat/cp_model_solver.h"
#include "ortools/sat/model.h"
#include "ortools/sat/sat_parameters.pb.h"
#include "ortools/util/time_limit.h"

#include <cmath>
#endif

namespace lsp {

#ifndef LSP_HAVE_CPSAT

bool cpsat_available()
{
    return false;
}
std::string cpsat_version()
{
    return {};
}
CpsatResult solve_cpsat(const Digraph&, Vertex, int, double, std::uint64_t, std::atomic<bool>*,
                        const std::function<void(const std::vector<Vertex>&, Weight)>&)
{
    throw std::runtime_error("this build of lsp has no CP-SAT (configure with OR-Tools to enable it)");
}

#else

namespace sat = operations_research::sat;

bool cpsat_available()
{
    return true;
}
std::string cpsat_version()
{
    return operations_research::OrToolsVersionString();
}

CpsatResult solve_cpsat(const Digraph& g, Vertex source, int workers, double seconds, std::uint64_t seed,
                        std::atomic<bool>* stop, const std::function<void(const std::vector<Vertex>&, Weight)>& on_solution)
{
    Stopwatch clock;
    CpsatResult res;
    const Vertex n = g.num_vertices();
    const int d = static_cast<int>(n); // the dummy vertex
    sat::CpModelBuilder cp;
    sat::CircuitConstraint circuit = cp.AddCircuitConstraint();
    std::vector<sat::BoolVar> arc_lit; // arc_lit[i]: the i-th arc of g in out-list order
    arc_lit.reserve(g.num_edges());
    sat::LinearExpr objective;
    for (Vertex u = 0; u < n; ++u)
        for (const auto& a : g.out(u))
        {
            const sat::BoolVar b = cp.NewBoolVar();
            circuit.AddArc(static_cast<int>(u), static_cast<int>(a.v), b);
            arc_lit.push_back(b);
            if (a.w != 0)
                objective += a.w * b;
        }
    for (Vertex v = 0; v < n; ++v)
    {
        const sat::BoolVar loop = cp.NewBoolVar();
        circuit.AddArc(static_cast<int>(v), static_cast<int>(v), loop);
        if (source == kNoVertex || v == source)
            circuit.AddArc(d, static_cast<int>(v), cp.NewBoolVar());
        circuit.AddArc(static_cast<int>(v), d, cp.NewBoolVar());
        if (v == source)
            cp.AddEquality(loop, 0);
    }
    cp.Maximize(objective);
    res.build_seconds = clock.seconds();

    sat::Model model;
    sat::SatParameters params;
    params.set_num_workers(std::max(1, workers));
    params.set_random_seed(static_cast<int>(seed % 2147483647ULL));
    params.set_log_search_progress(false);
    if (seconds > 0)
        params.set_max_time_in_seconds(std::max(0.01, seconds - clock.seconds()));
    model.Add(sat::NewSatParameters(params));
    if (stop != nullptr)
        model.GetOrCreate<operations_research::TimeLimit>()->RegisterExternalBooleanAsLimit(stop);

    std::vector<Vertex> succ(static_cast<std::size_t>(n));
    std::vector<char> has_pred(static_cast<std::size_t>(n));
    model.Add(sat::NewFeasibleSolutionObserver([&](const sat::CpSolverResponse& r) {
        const auto value = static_cast<Weight>(std::llround(r.objective_value()));
        if (value <= res.value)
            return;
        std::ranges::fill(succ, kNoVertex);
        std::ranges::fill(has_pred, 0);
        // decode: walk the out-lists in the order in which the literals were created
        std::size_t i = 0;
        for (Vertex u = 0; u < n; ++u)
            for (const auto& a : g.out(u))
            {
                if (sat::SolutionBooleanValue(r, arc_lit[i]))
                {
                    succ[static_cast<std::size_t>(u)] = a.v;
                    has_pred[static_cast<std::size_t>(a.v)] = 1;
                }
                ++i;
            }
        std::vector<Vertex> path;
        Vertex start = kNoVertex;
        for (Vertex v = 0; v < n && start == kNoVertex; ++v)
            if (succ[static_cast<std::size_t>(v)] != kNoVertex && !has_pred[static_cast<std::size_t>(v)])
                start = v;
        if (start == kNoVertex) // a single-vertex path (or the source alone)
            path = {source != kNoVertex ? source : 0};
        else
            for (Vertex v = start; v != kNoVertex; v = succ[static_cast<std::size_t>(v)])
                path.push_back(v);
        res.value = value;
        ++res.solutions;
        on_solution(path, value);
    }));

    const sat::CpSolverResponse r = sat::SolveCpModel(cp.Build(), &model);
    res.status = sat::CpSolverStatus_Name(r.status());
    if (r.status() == sat::CpSolverStatus::OPTIMAL || r.status() == sat::CpSolverStatus::FEASIBLE)
    {
        res.bound_valid = true;
        res.bound = static_cast<Weight>(std::floor(r.best_objective_bound() + 1e-6));
        if (r.status() == sat::CpSolverStatus::OPTIMAL)
            res.bound = static_cast<Weight>(std::llround(r.objective_value()));
    }
    res.seconds = clock.seconds();
    return res;
}

#endif

} // namespace lsp
