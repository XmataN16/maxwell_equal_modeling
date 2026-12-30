#include "maxwell/solvers/wave_solver.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "maxwell/fdm/boundary_ops.hpp"
#include "maxwell/fdm/central.hpp"
#include "maxwell/solver/initial_field.hpp"
#include "maxwell/types/constants.hpp"

namespace maxwell {

namespace {

void validate_wave_config(const ProblemConfig& config) {
    if (config.solver != SolverKind::Wave) {
        throw std::invalid_argument("WaveSolver: config.solver must be SolverKind::Wave");
    }
    config.grid.validate();
    const GridShape& shape = config.grid.shape();
    if (shape.nx < 4 || shape.ny < 4 || shape.nz < 4) {
        throw std::invalid_argument(
            "WaveSolver: at least 4 nodes per axis are required for the 2nd-order Laplacian");
    }
    config.medium.validate(shape);
    config.boundaries.validate();

    for (const Face face : all_faces) {
        if (config.boundaries[face].type == BoundaryType::Absorbing) {
            throw std::invalid_argument(
                "WaveSolver: absorbing boundaries are not implemented yet; use Dirichlet, "
                "Neumann or Periodic");
        }
    }
    if (!std::isfinite(config.wave.dt) || config.wave.dt < 0.0) {
        throw std::invalid_argument("WaveSolver: dt must be finite and >= 0");
    }
    if (config.wave.steps == 0) {
        throw std::invalid_argument("WaveSolver: steps must be > 0");
    }
}

}  // namespace

WaveSolver::WaveSolver(const ProblemConfig& config) : config_(config) {}

SolverKind WaveSolver::kind() const noexcept { return SolverKind::Wave; }

std::string_view WaveSolver::name() const noexcept { return "wave_3d_fdm"; }

const ProblemConfig& WaveSolver::config() const noexcept { return config_; }

void WaveSolver::initialize() {
    validate_wave_config(config_);

    const StructuredGrid3D& grid = config_.grid;
    const GridShape& shape = grid.shape();
    const BoundarySet& bc = config_.boundaries;

    // c^2(r) = c0^2 / (epsilon_r * mu_r)
    speed_squared_.resize(shape);
    Real c_max = 0.0;
    for (std::size_t idx = 0; idx < speed_squared_.size(); ++idx) {
        const Real c = constants::c0 /
                       std::sqrt(config_.medium.epsilon_r[idx] * config_.medium.mu_r[idx]);
        speed_squared_[idx] = c * c;
        if (c > c_max) c_max = c;
    }

    const Real inverse_h2 = 1.0 / (grid.dx() * grid.dx()) + 1.0 / (grid.dy() * grid.dy()) +
                            1.0 / (grid.dz() * grid.dz());
    const Real dt_max = 1.0 / (c_max * std::sqrt(inverse_h2));
    if (config_.wave.dt > 0.0) {
        if (config_.wave.dt > dt_max * (1.0 + 1e-12)) {
            std::ostringstream message;
            message << "WaveSolver: dt = " << config_.wave.dt
                    << " exceeds the CFL limit dt_max = " << dt_max << " s";
            throw std::invalid_argument(message.str());
        }
        dt_ = config_.wave.dt;
    } else {
        dt_ = 0.9 * dt_max;  // safety factor for automatic time step
    }

    u_ = make_scalar_field(config_.wave.u, grid);
    initial_velocity_ = make_scalar_field(config_.wave.u_dot, grid);

    // Dirichlet boundary values are prescribed for u; the velocity at those
    // nodes is zero because u does not change in time there.
    for (std::size_t k = 0; k < shape.nz; ++k) {
        for (std::size_t j = 0; j < shape.ny; ++j) {
            for (std::size_t i = 0; i < shape.nx; ++i) {
                if (const auto value = fdm::dirichlet_value_at(grid, bc, i, j, k)) {
                    u_(i, j, k) = *value;
                    initial_velocity_(i, j, k) = 0.0;
                }
            }
        }
    }

    u_prev_ = u_;
    u_next_ = u_;
    step_count_ = 0;
    time_ = 0.0;
    first_step_ = true;
    initialized_ = true;
}

void WaveSolver::step() {
    if (!initialized_) {
        throw std::logic_error("WaveSolver::step: initialize() must be called first");
    }

    const StructuredGrid3D& grid = config_.grid;
    const BoundarySet& bc = config_.boundaries;
    const ScalarField3D lap = fdm::laplacian(u_, grid, bc);
    const Real dt2 = dt_ * dt_;

    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                if (const auto value = fdm::dirichlet_value_at(grid, bc, i, j, k)) {
                    u_next_(i, j, k) = *value;
                    continue;
                }
                const Real acceleration = speed_squared_(i, j, k) * lap(i, j, k);
                if (first_step_) {
                    // Taylor start from u(0) and u_t(0): u(dt) = u0 + dt*v0 + dt^2/2 * u_tt(0)
                    u_next_(i, j, k) = u_(i, j, k) + dt_ * initial_velocity_(i, j, k) +
                                       0.5 * dt2 * acceleration;
                } else {
                    // Leapfrog: u^{n+1} = 2 u^n - u^{n-1} + dt^2 * c^2 * Laplacian(u^n)
                    u_next_(i, j, k) =
                        2.0 * u_(i, j, k) - u_prev_(i, j, k) + dt2 * acceleration;
                }
            }
        }
    }

    std::swap(u_prev_, u_);
    std::swap(u_, u_next_);
    ++step_count_;
    time_ = static_cast<Real>(step_count_) * dt_;
    first_step_ = false;
}

void WaveSolver::run() {
    if (!initialized_) {
        throw std::logic_error("WaveSolver::run: initialize() must be called first");
    }
    while (!finished()) step();
}

bool WaveSolver::finished() const noexcept {
    return initialized_ && step_count_ >= config_.wave.steps;
}

std::size_t WaveSolver::iterations_done() const noexcept { return step_count_; }

}  // namespace maxwell
