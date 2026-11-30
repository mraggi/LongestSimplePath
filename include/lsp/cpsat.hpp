// Optional exact solver: the circuit model of the problem solved by CP-SAT (Google OR-Tools).
// Compiled in only when CMake finds OR-Tools (option LSP_WITH_CPSAT); otherwise cpsat_available()
// is false and solve_cpsat throws.
#pragma once

#include "lsp/graph.hpp"

#include <atomic>
#include <functional>
#include <string>
#include <vector>

namespace lsp {

[[nodiscard]] bool cpsat_available();
[[nodiscard]] std::string cpsat_version(); // empty when not available

struct CpsatResult
{
    std::string status;            // UNKNOWN, FEASIBLE, OPTIMAL, INFEASIBLE, MODEL_INVALID
    Weight value = kNegInf;        // best objective found (kNegInf: none)
    Weight bound = 0;              // upper bound on every simple path (valid when bound_valid)
    bool bound_valid = false;
    int solutions = 0;             // improving solutions reported
    double seconds = 0;            // total, including building the model
    double build_seconds = 0;
};

// Model (as in the paper's appendix): a dummy vertex d closes the path into a cycle d -> p_1 -> ... -> p_k -> d,
// every unused vertex takes its self-loop, and AddCircuit requires the chosen literals to form one cycle plus
// self-loops. With `source` set, only d -> source leaves d, and `g` must have no arcs into source.
// Every improving solution is passed to on_solution as a path of g with its weight. The search stops after
// `seconds` (<= 0: no limit) or as soon as *stop becomes true. workers = CP-SAT threads.
CpsatResult solve_cpsat(const Digraph& g, Vertex source, int workers, double seconds, std::uint64_t seed,
                        std::atomic<bool>* stop, const std::function<void(const std::vector<Vertex>&, Weight)>& on_solution);

} // namespace lsp
