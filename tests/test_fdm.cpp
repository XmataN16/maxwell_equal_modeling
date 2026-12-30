#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "maxwell/fdm/boundary_ops.hpp"
#include "maxwell/fdm/central.hpp"
#include "maxwell/types/constants.hpp"
#include "test_framework.hpp"

using namespace maxwell;

namespace {

Real max_abs_diff(const ScalarField3D& a, const ScalarField3D& b) {
    Real result = 0.0;
    for (std::size_t idx = 0; idx < a.size(); ++idx) {
        result = std::max(result, std::abs(a[idx] - b[idx]));
    }
    return result;
}

}  // namespace

TEST_CASE(periodic_gradient_laplacian_converge) {
    const std::size_t n = 48;
    const Real two_pi = 2.0 * constants::pi;
    const StructuredGrid3D grid(GridShape{n, n, n}, GridSpacing{two_pi / n, two_pi / n, two_pi / n});
    const BoundarySet bc = BoundarySet::periodic();

    ScalarField3D f(grid.shape());
    ScalarField3D exact_lap(grid.shape());
    VectorField3D exact_grad(grid.shape());
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                const Real x = grid.x(i);
                const Real y = grid.y(j);
                const Real z = grid.z(k);
                f(i, j, k) = std::sin(x) + std::cos(y) + std::sin(z);
                exact_lap(i, j, k) = -f(i, j, k);
                exact_grad.set(i, j, k,
                               Vec3{std::cos(x), -std::sin(y), std::cos(z)});
            }
        }
    }

    const VectorField3D grad = fdm::gradient(f, grid, bc);
    for (std::size_t c = 0; c < 3; ++c) {
        CHECK(max_abs_diff(grad.component(c), exact_grad.component(c)) < 5e-3);
    }

    const ScalarField3D lap = fdm::laplacian(f, grid, bc);
    CHECK(max_abs_diff(lap, exact_lap) < 6e-3);

    // Periodic wrap: the derivative at i = 0 uses nodes n-1 and 1.
    const ScalarField3D dfdx = fdm::first_derivative(f, 0, grid, bc);
    CHECK(std::abs(dfdx(0, 0, 0) - std::cos(0.0)) < 5e-3);
    CHECK(std::abs(dfdx(n - 1, 5, 7) - std::cos(grid.x(n - 1))) < 5e-3);
    CHECK(std::abs(fdm::d1_at(f, 0, 0, 5, 7, grid, bc) - dfdx(0, 5, 7)) < 1e-14);
    const ScalarField3D d2x = fdm::second_derivative(f, 0, grid, bc);
    CHECK(std::abs(fdm::d2_at(f, 0, 0, 5, 7, grid, bc) - d2x(0, 5, 7)) < 1e-12);
}

TEST_CASE(dirichlet_one_sided_boundary_stencils) {
    const std::size_t nx = 21;
    const Real h = 0.05;
    const StructuredGrid3D grid(GridShape{nx, 4, 4}, GridSpacing{h, 0.25, 0.25});
    const BoundarySet bc = BoundarySet::dirichlet(0.0);

    ScalarField3D f(grid.shape());
    for (std::size_t k = 0; k < 4; ++k) {
        for (std::size_t j = 0; j < 4; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                const Real x = grid.x(i);
                f(i, j, k) = x * x;
            }
        }
    }

    for (std::size_t i = 0; i < nx; ++i) {
        const Real x = grid.x(i);
        CHECK_NEAR(fdm::d1_at(f, 0, i, 2, 2, grid, bc), 2.0 * x, 1e-10);
        CHECK_NEAR(fdm::d2_at(f, 0, i, 2, 2, grid, bc), 2.0, 1e-9);
    }
    // x^2 is constant along y and z, so their boundary stencils must return 0.
    CHECK_NEAR(fdm::d2_at(f, 1, 2, 0, 0, grid, bc), 0.0, 1e-12);
    CHECK_NEAR(fdm::d2_at(f, 2, 2, 0, 3, grid, bc), 0.0, 1e-12);
}

TEST_CASE(neumann_ghost_boundary_stencils) {
    const std::size_t nx = 41;
    const Real dx = 0.025;
    const StructuredGrid3D grid(GridShape{nx, 4, 4}, GridSpacing{dx, 0.25, 0.25});

    // Homogeneous Neumann on x faces, periodic in y and z.
    BoundarySet bc = BoundarySet::periodic();
    bc[Face::XMin] = {BoundaryType::Neumann, 0.0};
    bc[Face::XMax] = {BoundaryType::Neumann, 0.0};
    bc.validate();

    ScalarField3D f(grid.shape());
    for (std::size_t k = 0; k < 4; ++k) {
        for (std::size_t j = 0; j < 4; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                f(i, j, k) = std::cos(constants::pi * grid.x(i));
            }
        }
    }

    // Boundary derivative equals the prescribed value 0.
    CHECK_NEAR(fdm::d1_at(f, 0, 0, 1, 1, grid, bc), 0.0, 0.0);
    CHECK_NEAR(fdm::d1_at(f, 0, nx - 1, 1, 1, grid, bc), 0.0, 0.0);

    for (std::size_t i = 0; i < nx; ++i) {
        const Real x = grid.x(i);
        const Real exact_d2 = -constants::pi * constants::pi * std::cos(constants::pi * x);
        CHECK(std::abs(fdm::d2_at(f, 0, i, 1, 1, grid, bc) - exact_d2) < 0.01);
        if (i > 0 && i + 1 < nx) {
            const Real exact_d1 = -constants::pi * std::sin(constants::pi * x);
            CHECK(std::abs(fdm::d1_at(f, 0, i, 1, 1, grid, bc) - exact_d1) < 0.02);
        }
    }
}

TEST_CASE(neumann_nonzero_boundary_value) {
    const std::size_t nx = 21;
    const Real h = 0.05;
    const StructuredGrid3D grid(GridShape{nx, 4, 4}, GridSpacing{h, 0.25, 0.25});
    BoundarySet bc = BoundarySet::periodic();
    bc[Face::XMin] = {BoundaryType::Neumann, 0.0};
    bc[Face::XMax] = {BoundaryType::Neumann, 2.0};
    bc.validate();

    ScalarField3D f(grid.shape());
    for (std::size_t k = 0; k < 4; ++k) {
        for (std::size_t j = 0; j < 4; ++j) {
            for (std::size_t i = 0; i < nx; ++i) f(i, j, k) = grid.x(i) * grid.x(i);
        }
    }

    CHECK_NEAR(fdm::d1_at(f, 0, 0, 1, 1, grid, bc), 0.0, 0.0);
    CHECK_NEAR(fdm::d1_at(f, 0, nx - 1, 1, 1, grid, bc), 2.0, 0.0);
    for (std::size_t i = 0; i < nx; ++i) {
        CHECK_NEAR(fdm::d2_at(f, 0, i, 1, 1, grid, bc), 2.0, 1e-9);
    }
}

TEST_CASE(absorbing_boundary_is_rejected_by_static_operators) {
    const StructuredGrid3D grid(GridShape{4, 4, 4}, GridSpacing{1.0, 1.0, 1.0});
    const BoundarySet bc = BoundarySet::all(BoundaryType::Absorbing);
    bc.validate();
    const ScalarField3D f(grid.shape(), 1.0);

    CHECK_THROWS_AS(fdm::d1_at(f, 0, 0, 1, 1, grid, bc), std::invalid_argument);
    CHECK_THROWS_AS(fdm::d2_at(f, 1, 1, 0, 1, grid, bc), std::invalid_argument);
    // Interior stencil does not touch the boundary type.
    CHECK_NEAR(fdm::d1_at(f, 0, 1, 1, 1, grid, bc), 0.0, 0.0);
}

TEST_CASE(derivative_validation_and_errors) {
    const StructuredGrid3D grid(GridShape{3, 4, 4}, GridSpacing{1.0, 1.0, 1.0});
    const BoundarySet bc = BoundarySet::periodic();
    const ScalarField3D f(grid.shape());

    CHECK_THROWS_AS(fdm::d1_at(f, 3, 0, 0, 0, grid, bc), std::invalid_argument);
    CHECK_THROWS_AS(fdm::d1_at(f, 0, 0, 0, 0, StructuredGrid3D(GridShape{4, 4, 4},
                                                              GridSpacing{1.0, 1.0, 1.0}),
                               bc),
                    std::invalid_argument);
    CHECK_THROWS_AS(fdm::d1_at(f, 0, 3, 0, 0, grid, bc), std::out_of_range);
    // N = 3 is enough for the first derivative, but not for the second.
    CHECK_NEAR(fdm::d1_at(f, 0, 0, 0, 0, grid, bc), 0.0, 0.0);
    CHECK_THROWS_AS(fdm::d2_at(f, 0, 0, 0, 0, grid, bc), std::invalid_argument);
    CHECK_THROWS_AS(fdm::laplacian(f, grid, bc), std::invalid_argument);
}

TEST_CASE(periodic_divergence_and_curl) {
    const std::size_t n = 32;
    const Real two_pi = 2.0 * constants::pi;
    const StructuredGrid3D grid(GridShape{n, n, n}, GridSpacing{two_pi / n, two_pi / n, two_pi / n});
    const BoundarySet bc = BoundarySet::periodic();

    VectorField3D v(grid.shape());
    ScalarField3D exact_div(grid.shape());
    VectorField3D exact_curl(grid.shape());
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                const Real x = grid.x(i);
                const Real y = grid.y(j);
                const Real z = grid.z(k);
                v.set(i, j, k, Vec3{std::sin(x) + std::sin(y), std::cos(y) + std::sin(z),
                                    std::sin(z) + std::sin(x)});
                exact_div(i, j, k) = std::cos(x) - std::sin(y) + std::cos(z);
                exact_curl.set(i, j, k, Vec3{-std::cos(z), -std::cos(x), -std::cos(y)});
            }
        }
    }

    const ScalarField3D div = fdm::divergence(v, grid, bc);
    CHECK(max_abs_diff(div, exact_div) < 0.02);

    const VectorField3D curl = fdm::curl(v, grid, bc);
    for (std::size_t c = 0; c < 3; ++c) {
        CHECK(max_abs_diff(curl.component(c), exact_curl.component(c)) < 0.02);
    }
}

TEST_CASE(dirichlet_boundary_application) {
    const StructuredGrid3D grid(GridShape{5, 5, 5}, GridSpacing{1.0, 1.0, 1.0});
    BoundarySet bc = BoundarySet::periodic();
    bc[Face::XMin] = {BoundaryType::Dirichlet, 1.0};
    bc[Face::XMax] = {BoundaryType::Dirichlet, 2.0};
    bc.validate();

    const auto low = fdm::dirichlet_value_at(grid, bc, 0, 2, 2);
    CHECK(low.has_value());
    CHECK_NEAR(*low, 1.0, 0.0);
    const auto high = fdm::dirichlet_value_at(grid, bc, 4, 2, 2);
    CHECK(high.has_value());
    CHECK_NEAR(*high, 2.0, 0.0);
    CHECK(!fdm::dirichlet_value_at(grid, bc, 2, 2, 2).has_value());
    CHECK(fdm::is_dirichlet_node(grid, bc, 0, 0, 0));

    ScalarField3D scalar(grid.shape(), 5.0);
    fdm::apply_dirichlet(scalar, grid, bc);
    CHECK_NEAR(scalar(0, 2, 2), 1.0, 0.0);
    CHECK_NEAR(scalar(4, 2, 2), 2.0, 0.0);
    CHECK_NEAR(scalar(2, 2, 2), 5.0, 0.0);
    CHECK_NEAR(scalar(0, 0, 4), 1.0, 0.0);

    VectorField3D vector(grid.shape(), 5.0);
    fdm::apply_dirichlet(vector, grid, bc);
    CHECK_NEAR(vector.x()(0, 2, 2), 1.0, 0.0);
    CHECK_NEAR(vector.y()(4, 2, 2), 2.0, 0.0);
    CHECK_NEAR(vector.z()(2, 2, 2), 5.0, 0.0);

    ScalarField3D wrong(GridShape{4, 5, 5}, 0.0);
    CHECK_THROWS_AS(fdm::apply_dirichlet(wrong, grid, bc), std::invalid_argument);
}
