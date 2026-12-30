#include "maxwell/solvers/maxwell_solver.hpp"

#include <stdexcept>

#include "maxwell/solver/initial_field.hpp"

namespace maxwell {

MaxwellSolver::MaxwellSolver(const ProblemConfig& config) : config_(config) {}

SolverKind MaxwellSolver::kind() const noexcept { return SolverKind::Maxwell; }

std::string_view MaxwellSolver::name() const noexcept { return "maxwell_3d"; }

const ProblemConfig& MaxwellSolver::config() const noexcept { return config_; }

void MaxwellSolver::initialize() {
    if (config_.solver != SolverKind::Maxwell) {
        throw std::invalid_argument("MaxwellSolver: config.solver must be SolverKind::Maxwell");
    }
    config_.grid.validate();
    config_.medium.validate(config_.grid.shape());
    config_.boundaries.validate();

    // Initial state is sampled at the grid nodes for now. The staggered Yee
    // layout and boundary conditions will be applied by the FDTD kernel.
    e_ = make_vector_field(config_.maxwell.e, config_.grid);
    h_ = make_vector_field(config_.maxwell.h, config_.grid);
    step_count_ = 0;
    initialized_ = true;
}

void MaxwellSolver::step() {
    throw std::logic_error("MaxwellSolver::step: Yee FDTD kernel is not implemented yet");
}

void MaxwellSolver::run() {
    if (!initialized_) {
        throw std::logic_error("MaxwellSolver::run: initialize() must be called first");
    }
    while (!finished()) step();
}

bool MaxwellSolver::finished() const noexcept {
    return initialized_ && step_count_ >= config_.maxwell.steps;
}

std::size_t MaxwellSolver::iterations_done() const noexcept { return step_count_; }

}  // namespace maxwell
