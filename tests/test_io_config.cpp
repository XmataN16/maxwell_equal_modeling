#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include "maxwell/config/config.hpp"
#include "maxwell/io/binary_io.hpp"
#include "maxwell/types/constants.hpp"
#include "test_framework.hpp"

using namespace maxwell;
namespace fs = std::filesystem;

namespace {

struct TempDir {
    fs::path path;

    TempDir() {
        path = fs::temp_directory_path() / "maxwell_equal_modeling_tests";
        std::error_code ec;
        fs::remove_all(path, ec);
        fs::create_directories(path);
    }

    ~TempDir() {
        std::error_code ec;
        fs::remove_all(path, ec);
    }
};

ProblemConfig problem_from_text(const std::string& text, const fs::path& base_dir = {}) {
    return problem_config_from_config(Config::from_string(text), base_dir);
}

const char* const kWaveConfig = R"cfg(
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
xmin = dirichlet 0
xmax = dirichlet 0
ymin = periodic
ymax = periodic
zmin = neumann 0
zmax = neumann 0

[material]
epsilon_r = 2.25
mu_r = 1
sigma = 0.0

[wave]
dt = 0
steps = 10

[wave.u]
type = gaussian
amplitude = 1.0
center = 0.5, 0.5, 0.5
width = 0.1, 0.2, 0.25

[wave.u_dot]
type = zero
)cfg";

}  // namespace

TEST_CASE(binary_scalar_and_vector_roundtrip) {
    TempDir temp;

    ScalarField3D scalar(GridShape{4, 3, 2});
    for (std::size_t idx = 0; idx < scalar.size(); ++idx) scalar[idx] = -1.5 + 0.37 * static_cast<Real>(idx);

    const fs::path scalar_path = temp.path / "scalar.mxwf";
    io::save_scalar_field(scalar_path, scalar);
    CHECK_EQ(fs::file_size(scalar_path), std::uintmax_t{48 + 24 * 8});

    const ScalarField3D scalar_loaded = io::load_scalar_field(scalar_path);
    CHECK(scalar_loaded.shape() == scalar.shape());
    for (std::size_t idx = 0; idx < scalar.size(); ++idx) {
        CHECK_NEAR(scalar_loaded[idx], scalar[idx], 0.0);
    }

    VectorField3D vector(GridShape{3, 4, 2});
    for (std::size_t k = 0; k < 2; ++k) {
        for (std::size_t j = 0; j < 4; ++j) {
            for (std::size_t i = 0; i < 3; ++i) {
                vector.set(i, j, k, Vec3{static_cast<Real>(i), 10.0 * static_cast<Real>(j),
                                         -static_cast<Real>(k)});
            }
        }
    }
    const fs::path vector_path = temp.path / "vector.mxwf";
    io::save_vector_field(vector_path, vector);
    CHECK_EQ(fs::file_size(vector_path), std::uintmax_t{48 + 3 * 24 * 8});

    const VectorField3D vector_loaded = io::load_vector_field(vector_path);
    CHECK(vector_loaded.shape() == vector.shape());
    for (std::size_t c = 0; c < 3; ++c) {
        for (std::size_t idx = 0; idx < vector.size(); ++idx) {
            CHECK_NEAR(vector_loaded.component(c)[idx], vector.component(c)[idx], 0.0);
        }
    }
}

TEST_CASE(binary_io_rejects_invalid_files) {
    TempDir temp;

    const ScalarField3D valid(GridShape{2, 2, 2}, 1.0);
    const fs::path scalar_path = temp.path / "valid.mxwf";
    io::save_scalar_field(scalar_path, valid);

    CHECK_THROWS_AS(io::load_vector_field(scalar_path), std::runtime_error);

    const VectorField3D valid_vector(GridShape{2, 2, 2}, 1.0);
    const fs::path vector_path = temp.path / "valid_vector.mxwf";
    io::save_vector_field(vector_path, valid_vector);
    CHECK_THROWS_AS(io::load_scalar_field(vector_path), std::runtime_error);

    const fs::path garbage_path = temp.path / "garbage.mxwf";
    {
        std::ofstream out(garbage_path, std::ios::binary);
        out << "this is not a field file";
    }
    CHECK_THROWS_AS(io::load_scalar_field(garbage_path), std::runtime_error);
    CHECK_THROWS_AS(io::load_vector_field(garbage_path), std::runtime_error);

    CHECK_THROWS_AS(io::load_scalar_field(temp.path / "missing.mxwf"), std::runtime_error);

    fs::resize_file(scalar_path, fs::file_size(scalar_path) - 1);
    CHECK_THROWS_AS(io::load_scalar_field(scalar_path), std::runtime_error);

    const fs::path empty_path = temp.path / "empty.mxwf";
    {
        std::ofstream out(empty_path, std::ios::binary);
    }
    CHECK_THROWS_AS(io::load_scalar_field(empty_path), std::runtime_error);
}

TEST_CASE(config_parser_basics) {
    const Config config = Config::from_string(
        "# leading comment\n"
        "[Solver]\n"
        "Type = Wave   ; inline comment\n"
        "[grid]\n"
        "nx = 8\n"
        "ny=4\n");

    CHECK(config.has("solver", "type"));
    CHECK(config.has("SOLVER", "TYPE"));
    CHECK(!config.has("solver", "missing"));
    CHECK_EQ(config.get_string("solver", "type"), std::string("Wave"));
    CHECK_EQ(config.get_string("grid", "nx"), std::string("8"));
    CHECK_EQ(config.get_string("grid", "ny", "default"), std::string("4"));
    CHECK_EQ(config.get_string("grid", "missing", "default"), std::string("default"));
    CHECK_EQ(config.keys("grid").size(), std::size_t{2});
    CHECK_EQ(config.section_names().size(), std::size_t{2});

    CHECK_THROWS_AS(Config::from_string("key = value\n"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_string("[grid]\nnx = 1\nnx = 2\n"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_string("[grid]\nnx = 1\n[grid]\nnx = 2\n"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_string("[grid\nnx = 1\n"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_string("[grid]\nnx\n"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_string("[grid]\nnx =\n"), std::runtime_error);
    CHECK_THROWS_AS(config.get_string("grid", "dz"), std::runtime_error);
    CHECK_THROWS_AS(Config::from_file("definitely_missing_config_file.cfg"), std::runtime_error);
}

TEST_CASE(config_wave_problem) {
    const ProblemConfig problem = problem_from_text(kWaveConfig);

    CHECK(problem.solver == SolverKind::Wave);
    CHECK_EQ(problem.grid.nx(), std::size_t{5});
    CHECK_EQ(problem.grid.nz(), std::size_t{5});
    CHECK_NEAR(problem.grid.dx(), 0.25, 1e-12);
    CHECK_NEAR(problem.grid.origin().y, 0.0, 0.0);

    CHECK(problem.boundaries[Face::XMin].type == BoundaryType::Dirichlet);
    CHECK(problem.boundaries[Face::YMin].type == BoundaryType::Periodic);
    CHECK(problem.boundaries[Face::ZMax].type == BoundaryType::Neumann);
    CHECK_NEAR(problem.boundaries[Face::XMin].value, 0.0, 0.0);

    CHECK_NEAR(problem.medium.epsilon_r(2, 2, 2), 2.25, 0.0);
    CHECK_NEAR(problem.medium.mu_r(0, 0, 0), 1.0, 0.0);
    CHECK_NEAR(problem.medium.sigma(4, 4, 4), 0.0, 0.0);

    CHECK_NEAR(problem.wave.dt, 0.0, 0.0);
    CHECK_EQ(problem.wave.steps, std::size_t{10});
    CHECK(problem.wave.u.type == InitialProfile::Gaussian);
    CHECK_NEAR(problem.wave.u.amplitude.x, 1.0, 0.0);
    CHECK_NEAR(problem.wave.u.center.z, 0.5, 0.0);
    CHECK_NEAR(problem.wave.u.width.y, 0.2, 0.0);
    CHECK(problem.wave.u_dot.type == InitialProfile::Zero);
}

TEST_CASE(config_grid_spacing_mode_and_defaults) {
    const ProblemConfig problem = problem_from_text(R"cfg(
[solver]
type = wave

[grid]
nx = 8
ny = 6
nz = 4
dx = 0.1
dy = 0.2
dz = 0.3
xmin = -0.5
ymin = 1.0
zmin = 2.0

[boundary]
xmin = dirichlet
xmax = dirichlet 2.5
ymin = neumann
ymax = neumann 1.0
zmin = periodic
zmax = periodic

[wave]
steps = 3
)cfg");

    CHECK_EQ(problem.grid.nx(), std::size_t{8});
    CHECK_NEAR(problem.grid.dx(), 0.1, 0.0);
    CHECK_NEAR(problem.grid.dy(), 0.2, 0.0);
    CHECK_NEAR(problem.grid.dz(), 0.3, 0.0);
    CHECK_NEAR(problem.grid.origin().x, -0.5, 0.0);
    CHECK_NEAR(problem.grid.origin().y, 1.0, 0.0);
    CHECK_NEAR(problem.grid.origin().z, 2.0, 0.0);
    CHECK(problem.boundaries[Face::XMin].type == BoundaryType::Dirichlet);
    CHECK_NEAR(problem.boundaries[Face::XMax].value, 2.5, 0.0);
    CHECK(problem.boundaries.periodic_axis(2));
    CHECK_NEAR(problem.medium.epsilon_r(0, 0, 0), 1.0, 0.0);
    CHECK_NEAR(problem.medium.sigma(0, 0, 0), 0.0, 0.0);
    CHECK_EQ(problem.wave.steps, std::size_t{3});
    CHECK(problem.wave.u.type == InitialProfile::Zero);
    CHECK(problem.wave.u_dot.type == InitialProfile::Zero);
}

TEST_CASE(config_maxwell_and_eikonal_problems) {
    const ProblemConfig maxwell = problem_from_text(R"cfg(
[solver]
type = maxwell

[grid]
nx = 6
ny = 6
nz = 6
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

[maxwell]
dt = 1e-16
steps = 4

[maxwell.e]
type = plane_wave
amplitude = 0, 1, 0
wave_vector = 0, 0, 2
phase = 0.5

[maxwell.h]
type = constant
amplitude = 1, 0, 0
)cfg");

    CHECK(maxwell.solver == SolverKind::Maxwell);
    CHECK(maxwell.boundaries.fully_periodic());
    CHECK(maxwell.maxwell.e.type == InitialProfile::PlaneWave);
    CHECK_NEAR(maxwell.maxwell.e.amplitude.y, 1.0, 0.0);
    CHECK_NEAR(maxwell.maxwell.e.wave_vector.z, 2.0, 0.0);
    CHECK_NEAR(maxwell.maxwell.e.phase, 0.5, 0.0);
    CHECK(maxwell.maxwell.h.type == InitialProfile::Constant);
    CHECK_NEAR(maxwell.maxwell.h.amplitude.x, 1.0, 0.0);
    CHECK_NEAR(maxwell.maxwell.dt, 1e-16, 0.0);
    CHECK_EQ(maxwell.maxwell.steps, std::size_t{4});

    const ProblemConfig eikonal = problem_from_text(R"cfg(
[solver]
type = eikonal

[grid]
nx = 9
ny = 9
nz = 9
xmin = -1
xmax = 1
ymin = -1
ymax = 1
zmin = -1
zmax = 1

[material]
epsilon_r = 2.25

[eikonal]
source = 0, 0, 0
tolerance = 1e-8
max_iterations = 25
)cfg");

    CHECK(eikonal.solver == SolverKind::Eikonal);
    CHECK(eikonal.eikonal.initial_t.type == InitialProfile::PointSource);
    CHECK_NEAR(eikonal.eikonal.initial_t.center.z, 0.0, 0.0);
    CHECK_NEAR(eikonal.eikonal.tolerance, 1e-8, 0.0);
    CHECK_EQ(eikonal.eikonal.max_iterations, std::size_t{25});
    CHECK_NEAR(eikonal.medium.epsilon_r(0, 0, 0), 2.25, 0.0);
}

TEST_CASE(config_material_and_initial_field_from_binary_files) {
    TempDir temp;
    const GridShape shape{5, 5, 5};

    ScalarField3D eps(shape);
    for (std::size_t idx = 0; idx < eps.size(); ++idx) eps[idx] = 1.0 + 0.01 * static_cast<Real>(idx);
    io::save_scalar_field(temp.path / "eps.mxwf", eps);

    ScalarField3D u0(shape);
    for (std::size_t idx = 0; idx < u0.size(); ++idx) u0[idx] = std::sin(0.1 * static_cast<Real>(idx));
    io::save_scalar_field(temp.path / "u0.mxwf", u0);

    const ProblemConfig problem = problem_from_text(R"cfg(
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

[material]
epsilon_file = eps.mxwf
mu_r = 1.5

[wave]
steps = 2

[wave.u]
type = from_file
file = u0.mxwf

[wave.u_dot]
type = from_file
file = eps.mxwf
)cfg",
                                             temp.path);

    for (std::size_t idx = 0; idx < eps.size(); ++idx) {
        CHECK_NEAR(problem.medium.epsilon_r[idx], eps[idx], 0.0);
    }
    CHECK_NEAR(problem.medium.mu_r[0], 1.5, 0.0);
    CHECK_NEAR(problem.medium.sigma[0], 0.0, 0.0);
    CHECK(problem.wave.u.type == InitialProfile::FromFile);
    CHECK(problem.wave.u.file == (temp.path / "u0.mxwf"));
    CHECK(problem.wave.u_dot.file == (temp.path / "eps.mxwf"));

    ScalarField3D wrong_shape(GridShape{4, 5, 5});
    io::save_scalar_field(temp.path / "wrong.mxwf", wrong_shape);

    const std::string bad_material = R"cfg(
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
[material]
epsilon_file = wrong.mxwf
)cfg";
    CHECK_THROWS_AS(problem_from_text(bad_material, temp.path), std::runtime_error);

    const std::string both_material = R"cfg(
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
[material]
epsilon_r = 2.0
epsilon_file = eps.mxwf
)cfg";
    CHECK_THROWS_AS(problem_from_text(both_material, temp.path), std::runtime_error);
}

TEST_CASE(config_rejects_bad_input) {
    auto text = [](const std::string& solver, const std::string& grid, const std::string& extra) {
        return "[solver]\ntype = " + solver + "\n[grid]\n" + grid + extra;
    };
    const std::string bounds =
        "nx = 4\nny = 4\nnz = 4\nxmin = 0\nxmax = 1\nymin = 0\nymax = 1\nzmin = 0\nzmax = 1\n";

    CHECK_THROWS_AS(problem_from_text(text("unknown", bounds, "")), std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("wave", bounds, "bogus = 1\n")), std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("wave", bounds, "") + "[maxwell]\nsteps = 1\n"),
                    std::runtime_error);
    CHECK_THROWS_AS(problem_from_text("[grid]\nnx = 4\n"), std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("wave", "nx = 4\nny = 4\nnz = 4\n", "")),
                    std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("wave", "nx = 4\nny = 4\nnz = 4\ndx = 0.1\n", "")),
                    std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("wave", bounds, "[boundary]\nxmin = periodic\nxmax = dirichlet 0\n")),
        std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("wave", bounds, "[boundary]\nxmin = bogus\n")),
                    std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("wave", bounds, "[material]\nepsilon_r = -1\n")),
        std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("wave", bounds, "[wave]\nsteps = 0\n")),
        std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("wave", bounds, "[wave.u]\ntype = gaussian\namplitude = 1\n"
                                               "width = 0.1, 0, 0.1\n")),
        std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("wave", bounds, "[wave.u]\ntype = gaussian\n")),
        std::runtime_error);
    CHECK_THROWS_AS(problem_from_text(text("eikonal", bounds, "")), std::runtime_error);
    CHECK_THROWS_AS(
        problem_from_text(text("eikonal", bounds, "[eikonal]\ntolerance = 1e-6\n")),
        std::runtime_error);
}
