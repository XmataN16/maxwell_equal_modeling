#include <algorithm>
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>

#include "maxwell/config/config.hpp"
#include "maxwell/io/binary_io.hpp"
#include "maxwell/solver/initial_field.hpp"
#include "maxwell/solver/solver_factory.hpp"
#include "maxwell/solvers/eikonal_solver.hpp"
#include "maxwell/solvers/maxwell_solver.hpp"
#include "maxwell/solvers/wave_solver.hpp"
#include "maxwell/types/constants.hpp"
#include "test_framework.hpp"

using namespace maxwell;
namespace fs = std::filesystem;

namespace {

ProblemConfig vacuum_problem(SolverKind kind, const StructuredGrid3D& grid, const BoundarySet& bc) {
    ProblemConfig config;
    config.solver = kind;
    config.grid = grid;
    config.medium = Medium::uniform(grid.shape(), 1.0, 1.0, 0.0);
    config.boundaries = bc;
    return config;
}

Real max_abs_diff(const ScalarField3D& a, const ScalarField3D& b) {
    Real result = 0.0;
    for (std::size_t idx = 0; idx < a.size(); ++idx) {
        result = std::max(result, std::abs(a[idx] - b[idx]));
    }
    return result;
}

struct DummySolver final : ISolver {
    ProblemConfig stored_config;
    SolverKind kind() const noexcept override { return SolverKind::Eikonal; }
    std::string_view name() const noexcept override { return "dummy"; }
    const ProblemConfig& config() const noexcept override { return stored_config; }
    void initialize() override {}
    void step() override {}
    void run() override {}
    bool finished() const noexcept override { return true; }
    std::size_t iterations_done() const noexcept override { return 0; }
};

}  // namespace

TEST_CASE(initial_field_profiles) {
    const StructuredGrid3D grid(GridShape{5, 5, 5}, GridSpacing{0.5, 0.5, 0.5});
    const int k = 2;  // node (2, 2, 2) is at (1, 1, 1)

    const ScalarField3D gaussian = make_scalar_field(
        FieldInitializer::gaussian({2.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {0.5, 0.5, 0.5}), grid);
    CHECK_NEAR(gaussian(k, k, k), 2.0, 1e-12);
    CHECK_NEAR(gaussian(k - 1, k, k), 2.0 * std::exp(-0.5), 1e-12);

    const VectorField3D vector_gaussian = make_vector_field(
        FieldInitializer::gaussian({1.0, 2.0, 3.0}, {1.0, 1.0, 1.0}, {0.5, 0.5, 0.5}), grid);
    CHECK_NEAR(vector_gaussian(k, k, k).x, 1.0, 1e-12);
    CHECK_NEAR(vector_gaussian(k, k, k).z, 3.0, 1e-12);
    CHECK_NEAR(vector_gaussian(k, k - 1, k).y, 2.0 * std::exp(-0.5), 1e-12);

    const ScalarField3D wave = make_scalar_field(
        FieldInitializer::plane_wave({3.0, 0.0, 0.0}, {constants::pi / 2.0, 0.0, 0.0}, constants::pi / 2.0),
        grid);
    CHECK_NEAR(wave(0, 0, 0), 0.0, 1e-12);   // x = 0: 3*cos(pi/2)
    CHECK_NEAR(wave(2, 0, 0), -3.0, 1e-12);  // x = 1: 3*cos(pi)

    const VectorField3D constant =
        make_vector_field(FieldInitializer::constant({1.0, -2.0, 3.0}), grid);
    CHECK_NEAR(constant(4, 4, 4).y, -2.0, 0.0);

    const ScalarField3D point =
        make_scalar_field(FieldInitializer::point_source({1.1, 1.0, 0.9}), grid);
    std::size_t finite_count = 0;
    for (std::size_t idx = 0; idx < point.size(); ++idx) {
        if (std::isfinite(point[idx])) ++finite_count;
    }
    CHECK_EQ(finite_count, std::size_t{1});
    CHECK_NEAR(point(k, k, k), 0.0, 0.0);

    CHECK_THROWS_AS(
        make_vector_field(FieldInitializer::point_source({0.0, 0.0, 0.0}), grid),
        std::invalid_argument);
    CHECK_THROWS_AS(
        make_scalar_field(FieldInitializer::gaussian({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 1.0, 1.0}),
                          grid),
        std::invalid_argument);

    const fs::path file = fs::temp_directory_path() / "maxwell_wrong_shape.mxwf";
    io::save_scalar_field(file, ScalarField3D(GridShape{4, 4, 4}, 1.0));
    CHECK_THROWS_AS(make_scalar_field(FieldInitializer::from_file(file), grid), std::invalid_argument);
    std::error_code ec;
    fs::remove(file, ec);
}

TEST_CASE(wave_solver_periodic_plane_wave) {
    const GridShape shape{48, 4, 4};
    const StructuredGrid3D grid(shape, GridSpacing{1.0 / 48.0, 0.25, 0.25});
    ProblemConfig config = vacuum_problem(SolverKind::Wave, grid, BoundarySet::periodic());

    const Real k = 2.0 * constants::pi;
    const Real omega = constants::c0 * k;
    config.wave.u = FieldInitializer::plane_wave({1.0, 0.0, 0.0}, {k, 0.0, 0.0}, 0.0);
    config.wave.u_dot = FieldInitializer::plane_wave({omega, 0.0, 0.0}, {k, 0.0, 0.0},
                                                     -constants::pi / 2.0);
    config.wave.steps = 24;

    WaveSolver solver(config);
    CHECK(solver.kind() == SolverKind::Wave);
    CHECK_EQ(solver.name(), std::string_view("wave_3d_fdm"));
    CHECK_THROWS_AS(solver.step(), std::logic_error);
    CHECK_THROWS_AS(solver.run(), std::logic_error);
    CHECK(!solver.finished());

    solver.initialize();
    CHECK(solver.time_step() > 0.0);
    CHECK_NEAR(solver.current_time(), 0.0, 0.0);
    CHECK(!solver.finished());
    CHECK_EQ(solver.iterations_done(), std::size_t{0});

    const Real inverse_h2 = 1.0 / (grid.dx() * grid.dx()) + 1.0 / (grid.dy() * grid.dy()) +
                            1.0 / (grid.dz() * grid.dz());
    const Real dt_max = 1.0 / (constants::c0 * std::sqrt(inverse_h2));
    CHECK(solver.time_step() <= dt_max);

    for (std::size_t kk = 0; kk < grid.nz(); ++kk) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                CHECK_NEAR(solver.displacement()(i, j, kk), std::cos(k * grid.x(i)), 1e-12);
            }
        }
    }

    solver.run();
    CHECK(solver.finished());
    CHECK_EQ(solver.iterations_done(), std::size_t{24});
    CHECK_NEAR(solver.current_time(), 24.0 * solver.time_step(), 1e-24);

    const Real t = solver.current_time();
    Real max_error = 0.0;
    for (std::size_t kk = 0; kk < grid.nz(); ++kk) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                const Real exact = std::cos(k * grid.x(i) - omega * t);
                max_error = std::max(max_error, std::abs(solver.displacement()(i, j, kk) - exact));
            }
        }
    }
    CHECK(max_error < 5e-3);
}

TEST_CASE(wave_solver_neumann_standing_wave) {
    const StructuredGrid3D grid(GridShape{41, 4, 4}, GridSpacing{0.025, 0.25, 0.25});
    BoundarySet bc = BoundarySet::periodic();
    bc[Face::XMin] = {BoundaryType::Neumann, 0.0};
    bc[Face::XMax] = {BoundaryType::Neumann, 0.0};

    ProblemConfig config = vacuum_problem(SolverKind::Wave, grid, bc);
    config.wave.u = FieldInitializer::plane_wave({1.0, 0.0, 0.0}, {constants::pi, 0.0, 0.0}, 0.0);
    config.wave.u_dot = FieldInitializer::zero();
    config.wave.steps = 20;

    WaveSolver solver(config);
    solver.initialize();
    solver.run();

    const Real t = solver.current_time();
    Real max_error = 0.0;
    for (std::size_t kk = 0; kk < grid.nz(); ++kk) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                const Real exact = std::cos(constants::pi * grid.x(i)) *
                                   std::cos(constants::pi * constants::c0 * t);
                max_error = std::max(max_error, std::abs(solver.displacement()(i, j, kk) - exact));
            }
        }
    }
    CHECK(max_error < 0.01);
}

TEST_CASE(wave_solver_dirichlet_gaussian_and_validation) {
    const StructuredGrid3D grid =
        StructuredGrid3D::from_bounds(GridShape{15, 15, 15}, Box3D{{-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}});
    ProblemConfig config = vacuum_problem(SolverKind::Wave, grid, BoundarySet::dirichlet(0.0));
    config.wave.u = FieldInitializer::gaussian({2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.3, 0.3, 0.3});
    config.wave.steps = 3;

    WaveSolver solver(config);
    solver.initialize();
    const ScalarField3D initial = solver.displacement();
    CHECK(initial.max() > 1.9);

    for (std::size_t kk = 0; kk < grid.nz(); ++kk) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                const bool boundary =
                    i == 0 || j == 0 || kk == 0 || i + 1 == grid.nx() || j + 1 == grid.ny() ||
                    kk + 1 == grid.nz();
                if (boundary) CHECK_NEAR(initial(i, j, kk), 0.0, 0.0);
            }
        }
    }

    solver.run();
    CHECK_EQ(solver.iterations_done(), std::size_t{3});
    CHECK(solver.finished());
    CHECK(max_abs_diff(solver.displacement(), initial) > 0.01);
    for (std::size_t idx = 0; idx < solver.displacement().size(); ++idx) {
        CHECK(std::isfinite(solver.displacement()[idx]));
    }

    // Explicit too-large time step is rejected by the CFL check.
    const Real inverse_h2 = 3.0 / (grid.dx() * grid.dx());
    const Real dt_max = 1.0 / (constants::c0 * std::sqrt(inverse_h2));
    ProblemConfig cfl_bad = config;
    cfl_bad.wave.dt = 2.0 * dt_max;
    WaveSolver cfl_solver(cfl_bad);
    CHECK_THROWS_AS(cfl_solver.initialize(), std::invalid_argument);

    // Explicit safe time step is used as is.
    ProblemConfig explicit_dt = config;
    explicit_dt.wave.dt = 0.5 * dt_max;
    WaveSolver explicit_solver(explicit_dt);
    explicit_solver.initialize();
    CHECK_NEAR(explicit_solver.time_step(), 0.5 * dt_max, 1e-24);
    explicit_solver.run();
    CHECK_NEAR(explicit_solver.current_time(), 3.0 * 0.5 * dt_max, 1e-22);

    // Absorbing BC is not available yet.
    ProblemConfig absorbing = config;
    absorbing.boundaries = BoundarySet::all(BoundaryType::Absorbing);
    WaveSolver absorbing_solver(absorbing);
    CHECK_THROWS_AS(absorbing_solver.initialize(), std::invalid_argument);

    // Wrong solver kind and too-small grid.
    ProblemConfig wrong_kind = config;
    wrong_kind.solver = SolverKind::Maxwell;
    WaveSolver wrong_kind_solver(wrong_kind);
    CHECK_THROWS_AS(wrong_kind_solver.initialize(), std::invalid_argument);

    ProblemConfig small_grid = vacuum_problem(
        SolverKind::Wave, StructuredGrid3D(GridShape{4, 4, 3}, GridSpacing{0.25, 0.25, 0.25}),
        BoundarySet::periodic());
    small_grid.wave.u = FieldInitializer::plane_wave({1.0, 0.0, 0.0}, {1.0, 0.0, 0.0});
    WaveSolver small_solver(small_grid);
    CHECK_THROWS_AS(small_solver.initialize(), std::invalid_argument);
}

TEST_CASE(config_to_wave_solver_end_to_end) {
    const ProblemConfig config = problem_config_from_config(Config::from_string(R"cfg(
[solver]
type = wave

[grid]
nx = 5
ny = 5
nz = 5
xmin = 0
xmax = 1
ymin = 0
ymax = 1
zmin = 0
zmax = 1

[boundary]
xmin = periodic
xmax = periodic
ymin = periodic
ymax = periodic
zmin = periodic
zmax = periodic

[wave]
steps = 2

[wave.u]
type = gaussian
amplitude = 2
center = 0.5, 0.5, 0.5
width = 0.2, 0.2, 0.2
)cfg"));

    const auto solver = SolverFactory::create(config);
    CHECK(dynamic_cast<WaveSolver*>(solver.get()) != nullptr);
    solver->initialize();
    const auto* wave = dynamic_cast<const WaveSolver*>(solver.get());
    CHECK(wave != nullptr);
    CHECK_NEAR(wave->displacement()(2, 2, 2), 2.0, 1e-12);
    solver->run();
    CHECK(solver->finished());
    CHECK_EQ(solver->iterations_done(), std::size_t{2});
    for (std::size_t idx = 0; idx < wave->displacement().size(); ++idx) {
        CHECK(std::isfinite(wave->displacement()[idx]));
    }
}

TEST_CASE(maxwell_solver_initialization_shell) {
    const GridShape shape{6, 6, 6};
    const StructuredGrid3D grid(shape, GridSpacing{0.1, 0.1, 0.1});
    ProblemConfig config = vacuum_problem(SolverKind::Maxwell, grid, BoundarySet::periodic());
    config.medium = Medium::uniform(shape, 4.0, 1.0, 0.0);
    config.maxwell.e = FieldInitializer::plane_wave({0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 0.0);
    config.maxwell.h = FieldInitializer::constant({0.0, 0.0, 0.5});
    config.maxwell.dt = 1e-12;
    config.maxwell.steps = 5;

    const auto base = SolverFactory::create(config);
    CHECK(dynamic_cast<MaxwellSolver*>(base.get()) != nullptr);
    CHECK(base->kind() == SolverKind::Maxwell);
    CHECK_EQ(base->name(), std::string_view("maxwell_3d"));
    CHECK_EQ(base->config().maxwell.steps, std::size_t{5});

    base->initialize();
    const auto* solver = dynamic_cast<const MaxwellSolver*>(base.get());
    CHECK(solver != nullptr);
    CHECK_NEAR(solver->electric_field().x()(1, 2, 3), 0.0, 0.0);
    CHECK_NEAR(solver->electric_field().y()(1, 2, 3), std::cos(0.3), 1e-12);
    CHECK_NEAR(solver->electric_field().z()(1, 2, 3), 0.0, 0.0);
    CHECK_NEAR(solver->magnetic_field().z()(0, 0, 0), 0.5, 0.0);
    CHECK(!base->finished());
    CHECK_EQ(base->iterations_done(), std::size_t{0});
    CHECK_THROWS_AS(base->step(), std::logic_error);
    CHECK_THROWS_AS(base->run(), std::logic_error);
}

TEST_CASE(eikonal_solver_initialization_shell) {
    const GridShape shape{9, 9, 9};
    const StructuredGrid3D grid(shape, GridSpacing{0.25, 0.25, 0.25}, {-1.0, -1.0, -1.0});
    ProblemConfig config = vacuum_problem(SolverKind::Eikonal, grid, BoundarySet::periodic());
    config.medium = Medium::uniform(shape, 2.25, 1.0, 0.0);
    config.eikonal.initial_t = FieldInitializer::point_source({0.0, 0.0, 0.0});
    config.eikonal.max_iterations = 7;

    const auto base = SolverFactory::create(config);
    CHECK(dynamic_cast<EikonalSolver*>(base.get()) != nullptr);
    CHECK(base->kind() == SolverKind::Eikonal);
    CHECK_EQ(base->name(), std::string_view("eikonal_3d"));
    base->initialize();

    const auto* solver = dynamic_cast<const EikonalSolver*>(base.get());
    CHECK(solver != nullptr);
    const ScalarField3D& t = solver->travel_time();
    CHECK(t.shape() == shape);
    CHECK_NEAR(t(4, 4, 4), 0.0, 0.0);
    std::size_t finite_count = 0;
    for (std::size_t idx = 0; idx < t.size(); ++idx) {
        if (std::isfinite(t[idx])) ++finite_count;
    }
    CHECK_EQ(finite_count, std::size_t{1});
    CHECK(!base->finished());
    CHECK_THROWS_AS(base->step(), std::logic_error);
    CHECK_THROWS_AS(base->run(), std::logic_error);

    // Initial travel time can be loaded from a binary field.
    const fs::path file = fs::temp_directory_path() / "maxwell_eikonal_t0.mxwf";
    ScalarField3D t0(shape);
    for (std::size_t i = 0; i < t0.size(); ++i) t0[i] = 0.01 * static_cast<Real>(i);
    io::save_scalar_field(file, t0);
    ProblemConfig from_file = config;
    from_file.eikonal.initial_t = FieldInitializer::from_file(file);
    EikonalSolver file_solver(from_file);
    file_solver.initialize();
    CHECK_NEAR(file_solver.travel_time()(8, 7, 6), t0(8, 7, 6), 0.0);
    std::error_code ec;
    fs::remove(file, ec);
}

TEST_CASE(solver_factory_registration) {
    CHECK(SolverFactory::is_registered(SolverKind::Maxwell));
    CHECK(SolverFactory::is_registered(SolverKind::Wave));
    CHECK(SolverFactory::is_registered(SolverKind::Eikonal));
    const auto kinds = SolverFactory::registered_kinds();
    CHECK(kinds.size() >= 3);
    for (const SolverKind kind : {SolverKind::Maxwell, SolverKind::Wave, SolverKind::Eikonal}) {
        CHECK(std::find(kinds.begin(), kinds.end(), kind) != kinds.end());
    }
    CHECK_THROWS_AS(SolverFactory::register_creator(SolverKind::Wave, {}), std::invalid_argument);

    struct RestoreBuiltin {
        ~RestoreBuiltin() {
            SolverFactory::register_creator(
                SolverKind::Eikonal, [](const ProblemConfig& config) -> std::unique_ptr<ISolver> {
                    return std::make_unique<EikonalSolver>(config);
                });
        }
    } restore;

    SolverFactory::register_creator(
        SolverKind::Eikonal, [](const ProblemConfig&) -> std::unique_ptr<ISolver> {
            return std::make_unique<DummySolver>();
        });
    ProblemConfig config;
    config.solver = SolverKind::Eikonal;
    const auto solver = SolverFactory::create(config);
    CHECK_EQ(solver->name(), std::string_view("dummy"));
}
