#pragma once

#include <cstddef>
#include <string_view>

#include "maxwell/solver/solver.hpp"
#include "maxwell/types/field.hpp"
#include "maxwell/types/problem.hpp"

namespace maxwell {

// 3D Eikonal solver |grad T| = n(r) / c0 (fast sweeping is planned for the next stage).
// For now the class validates the configuration, loads the initial travel-time
// field and serves as the factory-registered Eikonal solver.
class EikonalSolver final : public ISolver {
public:
    explicit EikonalSolver(const ProblemConfig& config);

    [[nodiscard]] SolverKind kind() const noexcept override;
    [[nodiscard]] std::string_view name() const noexcept override;
    [[nodiscard]] const ProblemConfig& config() const noexcept override;

    void initialize() override;
    void step() override;
    void run() override;

    [[nodiscard]] bool finished() const noexcept override;
    [[nodiscard]] std::size_t iterations_done() const noexcept override;

    [[nodiscard]] const ScalarField3D& travel_time() const noexcept { return travel_time_; }

private:
    ProblemConfig config_;
    ScalarField3D travel_time_;
    std::size_t iteration_count_ = 0;
    bool initialized_ = false;
};

}  // namespace maxwell
