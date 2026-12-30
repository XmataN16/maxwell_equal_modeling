#pragma once

#include <cstddef>
#include <string_view>

#include "maxwell/types/problem.hpp"

namespace maxwell {

// Common interface of all numerical solvers.
//
// Lifecycle:
//   solver->initialize();   // validates config, loads initial state, applies BC
//   solver->run();          // performs steps until finished() is true
// or manually:
//   solver->initialize();
//   while (!solver->finished()) solver->step();
class ISolver {
public:
    virtual ~ISolver() = default;

    [[nodiscard]] virtual SolverKind kind() const noexcept = 0;
    [[nodiscard]] virtual std::string_view name() const noexcept = 0;
    [[nodiscard]] virtual const ProblemConfig& config() const noexcept = 0;

    // (Re)sets fields to t = 0 from the configuration. May be called again to reset.
    virtual void initialize() = 0;

    // Advances the solution by one step / iteration. Requires initialize().
    virtual void step() = 0;

    // Calls step() until finished() is true. Requires initialize().
    virtual void run() = 0;

    [[nodiscard]] virtual bool finished() const noexcept = 0;
    [[nodiscard]] virtual std::size_t iterations_done() const noexcept = 0;
};

}  // namespace maxwell
