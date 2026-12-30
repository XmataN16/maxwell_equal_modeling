#pragma once

#include <functional>
#include <memory>
#include <vector>

#include "maxwell/solver/solver.hpp"
#include "maxwell/types/problem.hpp"

namespace maxwell {

// Factory of solvers. Built-in creators are registered for Maxwell, Wave and
// Eikonal; a custom creator can override a built-in one or add a new kind.
class SolverFactory {
public:
    using Creator = std::function<std::unique_ptr<ISolver>(const ProblemConfig&)>;

    // Throws std::invalid_argument if config.solver has no registered creator.
    [[nodiscard]] static std::unique_ptr<ISolver> create(const ProblemConfig& config);

    static void register_creator(SolverKind kind, Creator creator);
    [[nodiscard]] static bool is_registered(SolverKind kind);
    [[nodiscard]] static std::vector<SolverKind> registered_kinds();
};

}  // namespace maxwell
