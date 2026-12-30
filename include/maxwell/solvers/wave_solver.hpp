#pragma once

#include <cstddef>
#include <string_view>

#include "maxwell/solver/solver.hpp"
#include "maxwell/types/field.hpp"
#include "maxwell/types/problem.hpp"

namespace maxwell {

// 3D scalar wave equation:
//     u_tt = c(r)^2 * Laplacian(u),   c(r) = c0 / sqrt(epsilon_r(r) * mu_r(r))
// Explicit central differences in time and space (2nd order).
// Supported boundary conditions: Dirichlet, Neumann, Periodic.
class WaveSolver final : public ISolver {
public:
    explicit WaveSolver(const ProblemConfig& config);

    [[nodiscard]] SolverKind kind() const noexcept override;
    [[nodiscard]] std::string_view name() const noexcept override;
    [[nodiscard]] const ProblemConfig& config() const noexcept override;

    void initialize() override;
    void step() override;
    void run() override;

    [[nodiscard]] bool finished() const noexcept override;
    [[nodiscard]] std::size_t iterations_done() const noexcept override;

    [[nodiscard]] Real time_step() const noexcept { return dt_; }
    [[nodiscard]] Real current_time() const noexcept { return time_; }
    [[nodiscard]] const ScalarField3D& displacement() const noexcept { return u_; }
    [[nodiscard]] const ScalarField3D& previous_displacement() const noexcept { return u_prev_; }

private:
    ProblemConfig config_;
    ScalarField3D speed_squared_;
    ScalarField3D u_;
    ScalarField3D u_prev_;
    ScalarField3D u_next_;
    ScalarField3D initial_velocity_;
    Real dt_ = 0.0;
    Real time_ = 0.0;
    std::size_t step_count_ = 0;
    bool initialized_ = false;
    bool first_step_ = true;
};

}  // namespace maxwell
