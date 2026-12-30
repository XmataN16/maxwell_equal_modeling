#include "maxwell/fdm/central.hpp"

#include <array>
#include <stdexcept>
#include <string>

namespace maxwell::fdm {

namespace {

void require_axis(std::size_t axis) {
    if (axis >= 3) throw std::invalid_argument("fdm: axis must be 0, 1 or 2");
}

void require_field_matches_grid(const ScalarField3D& field, const StructuredGrid3D& grid,
                                const char* what) {
    if (!(field.shape() == grid.shape())) {
        throw std::invalid_argument(std::string(what) + ": field shape does not match the grid");
    }
}

void require_node(const StructuredGrid3D& grid, std::size_t i, std::size_t j, std::size_t k,
                  const char* what) {
    if (!grid.contains(i, j, k)) {
        throw std::out_of_range(std::string(what) + ": node index is outside the grid");
    }
}

[[nodiscard]] std::size_t axis_length(const GridShape& shape, std::size_t axis) {
    return axis == 0 ? shape.nx : (axis == 1 ? shape.ny : shape.nz);
}

[[nodiscard]] Real axis_spacing(const GridSpacing& spacing, std::size_t axis) {
    return spacing[axis];
}

[[nodiscard]] std::size_t axis_position(std::size_t i, std::size_t j, std::size_t k,
                                        std::size_t axis) {
    return axis == 0 ? i : (axis == 1 ? j : k);
}

[[nodiscard]] Real boundary_stencil(const BoundaryCondition& bc, const char* what) {
    if (bc.type == BoundaryType::Absorbing) {
        throw std::invalid_argument(std::string(what) +
                                    ": absorbing boundaries are not supported by static FDM "
                                    "operators; they are handled by time-dependent solvers");
    }
    return bc.value;
}

// Returns f at an offset along `axis` from node (i, j, k). Index wraps around,
// which is harmless for interior non-periodic stencils (offsets stay in range)
// and gives periodic wrapping for boundary stencils.
[[nodiscard]] Real offset_value(const ScalarField3D& f, const GridShape& shape, std::size_t axis,
                                std::size_t i, std::size_t j, std::size_t k, std::ptrdiff_t offset) {
    const std::size_t n = axis_length(shape, axis);
    const std::size_t m = wrap_index(static_cast<std::ptrdiff_t>(axis_position(i, j, k, axis)) + offset, n);
    if (axis == 0) return f(m, j, k);
    if (axis == 1) return f(i, m, k);
    return f(i, j, m);
}

[[nodiscard]] Real d1_impl(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j,
                           std::size_t k, const StructuredGrid3D& grid, const BoundarySet& bc) {
    const GridShape& shape = grid.shape();
    const std::size_t n = axis_length(shape, axis);
    const Real h = axis_spacing(grid.spacing(), axis);
    const std::size_t m = axis_position(i, j, k, axis);
    const BoundaryCondition& low = bc[low_face(axis)];
    const BoundaryCondition& high = bc[high_face(axis)];

    auto v = [&](std::ptrdiff_t offset) {
        return offset_value(f, shape, axis, i, j, k, offset);
    };

    if (m == 0) {
        switch (low.type) {
            case BoundaryType::Periodic:
                return (v(1) - v(-1)) / (2.0 * h);
            case BoundaryType::Neumann:
                return boundary_stencil(low, "fdm::d1");
            case BoundaryType::Dirichlet:
                return (-3.0 * v(0) + 4.0 * v(1) - v(2)) / (2.0 * h);
            case BoundaryType::Absorbing:
                throw std::invalid_argument("fdm::d1: absorbing boundaries are not supported");
        }
    } else if (m + 1 == n) {
        switch (high.type) {
            case BoundaryType::Periodic:
                return (v(1) - v(-1)) / (2.0 * h);
            case BoundaryType::Neumann:
                return boundary_stencil(high, "fdm::d1");
            case BoundaryType::Dirichlet:
                return (3.0 * v(0) - 4.0 * v(-1) + v(-2)) / (2.0 * h);
            case BoundaryType::Absorbing:
                throw std::invalid_argument("fdm::d1: absorbing boundaries are not supported");
        }
    }
    return (v(1) - v(-1)) / (2.0 * h);
}

[[nodiscard]] Real d2_impl(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j,
                           std::size_t k, const StructuredGrid3D& grid, const BoundarySet& bc) {
    const GridShape& shape = grid.shape();
    const std::size_t n = axis_length(shape, axis);
    const Real h = axis_spacing(grid.spacing(), axis);
    const Real inv_h2 = 1.0 / (h * h);
    const std::size_t m = axis_position(i, j, k, axis);
    const BoundaryCondition& low = bc[low_face(axis)];
    const BoundaryCondition& high = bc[high_face(axis)];

    auto v = [&](std::ptrdiff_t offset) {
        return offset_value(f, shape, axis, i, j, k, offset);
    };

    if (m == 0) {
        switch (low.type) {
            case BoundaryType::Periodic:
                return (v(1) - 2.0 * v(0) + v(-1)) * inv_h2;
            case BoundaryType::Neumann:
                return (2.0 * v(1) - 2.0 * v(0) - 2.0 * h * low.value) * inv_h2;
            case BoundaryType::Dirichlet:
                return (2.0 * v(0) - 5.0 * v(1) + 4.0 * v(2) - v(3)) * inv_h2;
            case BoundaryType::Absorbing:
                throw std::invalid_argument("fdm::d2: absorbing boundaries are not supported");
        }
    } else if (m + 1 == n) {
        switch (high.type) {
            case BoundaryType::Periodic:
                return (v(1) - 2.0 * v(0) + v(-1)) * inv_h2;
            case BoundaryType::Neumann:
                return (2.0 * v(-1) - 2.0 * v(0) + 2.0 * h * high.value) * inv_h2;
            case BoundaryType::Dirichlet:
                return (2.0 * v(0) - 5.0 * v(-1) + 4.0 * v(-2) - v(-3)) * inv_h2;
            case BoundaryType::Absorbing:
                throw std::invalid_argument("fdm::d2: absorbing boundaries are not supported");
        }
    }
    return (v(1) - 2.0 * v(0) + v(-1)) * inv_h2;
}

void validate_stencil(const ScalarField3D& f, const StructuredGrid3D& grid, const BoundarySet& bc,
                      std::size_t axis, std::size_t min_nodes, const char* what) {
    require_axis(axis);
    require_field_matches_grid(f, grid, what);
    bc.validate();
    const std::size_t n = axis_length(grid.shape(), axis);
    if (n < min_nodes) {
        throw std::invalid_argument(std::string(what) + ": at least " + std::to_string(min_nodes) +
                                    " nodes are required along axis " + std::to_string(axis));
    }
}

}  // namespace

Real d1_at(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j, std::size_t k,
           const StructuredGrid3D& grid, const BoundarySet& bc) {
    validate_stencil(f, grid, bc, axis, 3, "fdm::d1_at");
    require_node(grid, i, j, k, "fdm::d1_at");
    return d1_impl(f, axis, i, j, k, grid, bc);
}

Real d2_at(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j, std::size_t k,
           const StructuredGrid3D& grid, const BoundarySet& bc) {
    validate_stencil(f, grid, bc, axis, 4, "fdm::d2_at");
    require_node(grid, i, j, k, "fdm::d2_at");
    return d2_impl(f, axis, i, j, k, grid, bc);
}

ScalarField3D first_derivative(const ScalarField3D& f, std::size_t axis,
                               const StructuredGrid3D& grid, const BoundarySet& bc) {
    validate_stencil(f, grid, bc, axis, 3, "fdm::first_derivative");
    ScalarField3D result(f.shape());
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                result(i, j, k) = d1_impl(f, axis, i, j, k, grid, bc);
            }
        }
    }
    return result;
}

ScalarField3D second_derivative(const ScalarField3D& f, std::size_t axis,
                                const StructuredGrid3D& grid, const BoundarySet& bc) {
    validate_stencil(f, grid, bc, axis, 4, "fdm::second_derivative");
    ScalarField3D result(f.shape());
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                result(i, j, k) = d2_impl(f, axis, i, j, k, grid, bc);
            }
        }
    }
    return result;
}

VectorField3D gradient(const ScalarField3D& f, const StructuredGrid3D& grid,
                       const BoundarySet& bc) {
    require_field_matches_grid(f, grid, "fdm::gradient");
    return VectorField3D(first_derivative(f, 0, grid, bc), first_derivative(f, 1, grid, bc),
                         first_derivative(f, 2, grid, bc));
}

ScalarField3D divergence(const VectorField3D& v, const StructuredGrid3D& grid,
                         const BoundarySet& bc) {
    require_field_matches_grid(v.x(), grid, "fdm::divergence");
    ScalarField3D result(v.shape(), 0.0);
    for (std::size_t axis = 0; axis < 3; ++axis) {
        result += first_derivative(v.component(axis), axis, grid, bc);
    }
    return result;
}

VectorField3D curl(const VectorField3D& v, const StructuredGrid3D& grid, const BoundarySet& bc) {
    require_field_matches_grid(v.x(), grid, "fdm::curl");

    ScalarField3D dz_dy = first_derivative(v.z(), 1, grid, bc);
    ScalarField3D dy_dz = first_derivative(v.y(), 2, grid, bc);
    ScalarField3D dx_dz = first_derivative(v.x(), 2, grid, bc);
    ScalarField3D dz_dx = first_derivative(v.z(), 0, grid, bc);
    ScalarField3D dy_dx = first_derivative(v.y(), 0, grid, bc);
    ScalarField3D dx_dy = first_derivative(v.x(), 1, grid, bc);

    return VectorField3D(dz_dy - dy_dz, dx_dz - dz_dx, dy_dx - dx_dy);
}

ScalarField3D laplacian(const ScalarField3D& f, const StructuredGrid3D& grid, const BoundarySet& bc) {
    validate_stencil(f, grid, bc, 0, 4, "fdm::laplacian");
    ScalarField3D result(f.shape());
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                result(i, j, k) = d2_impl(f, 0, i, j, k, grid, bc) +
                                  d2_impl(f, 1, i, j, k, grid, bc) +
                                  d2_impl(f, 2, i, j, k, grid, bc);
            }
        }
    }
    return result;
}

}  // namespace maxwell::fdm
