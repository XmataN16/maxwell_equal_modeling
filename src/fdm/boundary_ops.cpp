#include "maxwell/fdm/boundary_ops.hpp"

#include <stdexcept>
#include <string>

namespace maxwell::fdm {

namespace {

void require_field_matches_grid(const ScalarField3D& field, const StructuredGrid3D& grid,
                                const char* what) {
    if (!(field.shape() == grid.shape())) {
        throw std::invalid_argument(std::string(what) + ": field shape does not match the grid");
    }
}

}  // namespace

std::optional<Real> dirichlet_value_at(const StructuredGrid3D& grid, const BoundarySet& bc,
                                       std::size_t i, std::size_t j, std::size_t k) {
    const bool on_low[3] = {i == 0, j == 0, k == 0};
    const bool on_high[3] = {i + 1 == grid.nx(), j + 1 == grid.ny(), k + 1 == grid.nz()};

    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (on_low[axis]) {
            const BoundaryCondition& condition = bc[low_face(axis)];
            if (condition.type == BoundaryType::Dirichlet) return condition.value;
        }
        if (on_high[axis]) {
            const BoundaryCondition& condition = bc[high_face(axis)];
            if (condition.type == BoundaryType::Dirichlet) return condition.value;
        }
    }
    return std::nullopt;
}

bool is_dirichlet_node(const StructuredGrid3D& grid, const BoundarySet& bc, std::size_t i,
                       std::size_t j, std::size_t k) {
    return dirichlet_value_at(grid, bc, i, j, k).has_value();
}

void apply_dirichlet(ScalarField3D& field, const StructuredGrid3D& grid, const BoundarySet& bc) {
    require_field_matches_grid(field, grid, "apply_dirichlet");
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                if (const auto value = dirichlet_value_at(grid, bc, i, j, k)) {
                    field(i, j, k) = *value;
                }
            }
        }
    }
}

void apply_dirichlet(VectorField3D& field, const StructuredGrid3D& grid, const BoundarySet& bc) {
    for (std::size_t component = 0; component < 3; ++component) {
        apply_dirichlet(field.component(component), grid, bc);
    }
}

}  // namespace maxwell::fdm
