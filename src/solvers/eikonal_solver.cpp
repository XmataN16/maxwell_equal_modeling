#include "maxwell/solvers/eikonal_solver.hpp"

#include <stdexcept>

#include "maxwell/solver/initial_field.hpp"

namespace maxwell {

EikonalSolver::EikonalSolver(const ProblemConfig& config) : config_(config) {}

SolverKind EikonalSolver::kind() const noexcept { return SolverKind::Eikonal; }

std::string_view EikonalSolver::name() const noexcept { return "eikonal_3d"; }

const ProblemConfig& EikonalSolver::config() const noexcept { return config_; }

void EikonalSolver::initialize() {
    if (config_.solver != SolverKind::Eikonal) {
        throw std::invalid_argument("EikonalSolver: config.solver must be SolverKind::Eikonal");
    }
    config_.grid.validate();
    config_.medium.validate(config_.grid.shape());
    config_.boundaries.validate();

    travel_time_ = make_scalar_field(config_.eikonal.initial_t, config_.grid);
    iteration_count_ = 0;
    initialized_ = true;
}

void EikonalSolver::step() {
    throw std::logic_error("EikonalSolver::step: fast sweeping kernel is not implemented yet");
}

void EikonalSolver::run() {
    if (!initialized_) {
        throw std::logic_error("EikonalSolver::run: initialize() must be called first");
    }
    while (!finished()) step();
}

bool EikonalSolver::finished() const noexcept {
    return initialized_ && iteration_count_ >= config_.eikonal.max_iterations;
}

std::size_t EikonalSolver::iterations_done() const noexcept { return iteration_count_; }

}  // namespace maxwell
