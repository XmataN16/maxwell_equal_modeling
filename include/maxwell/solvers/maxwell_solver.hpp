#pragma once

#include <cstddef>
#include <string_view>

#include "maxwell/solver/solver.hpp"
#include "maxwell/types/field.hpp"
#include "maxwell/types/problem.hpp"

namespace maxwell {

// 3D Maxwell solver (Yee FDTD is planned for the next stage).
// For now the class validates the configuration, loads the initial E/H fields
// and serves as the factory-registered Maxwell solver.
class MaxwellSolver final : public ISolver {
public:
    explicit MaxwellSolver(const ProblemConfig& config);

    [[nodiscard]] SolverKind kind() const noexcept override;
    [[nodiscard]] std::string_view name() const noexcept override;
    [[nodiscard]] const ProblemConfig& config() const noexcept override;

    void initialize() override;
    void step() override;
    void run() override;

    [[nodiscard]] bool finished() const noexcept override;
    [[nodiscard]] std::size_t iterations_done() const noexcept override;

    [[nodiscard]] const VectorField3D& electric_field() const noexcept { return e_; }
    [[nodiscard]] const VectorField3D& magnetic_field() const noexcept { return h_; }

private:
    ProblemConfig config_;
    VectorField3D e_;
    VectorField3D h_;
    std::size_t step_count_ = 0;
    bool initialized_ = false;
};

}  // namespace maxwell
