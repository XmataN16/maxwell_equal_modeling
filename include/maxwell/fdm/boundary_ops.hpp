#pragma once

#include <cstddef>
#include <optional>

#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/types/boundary.hpp"
#include "maxwell/types/field.hpp"

namespace maxwell::fdm {

// If node (i, j, k) lies on at least one Dirichlet face, returns the prescribed
// value. At edges/corners the first matching face in Face order wins
// (XMin, XMax, YMin, YMax, ZMin, ZMax).
[[nodiscard]] std::optional<Real> dirichlet_value_at(const StructuredGrid3D& grid,
                                                     const BoundarySet& bc, std::size_t i,
                                                     std::size_t j, std::size_t k);

[[nodiscard]] bool is_dirichlet_node(const StructuredGrid3D& grid, const BoundarySet& bc,
                                     std::size_t i, std::size_t j, std::size_t k);

// Enforces Dirichlet values on all boundary nodes of the field.
// All vector components receive the same face value.
void apply_dirichlet(ScalarField3D& field, const StructuredGrid3D& grid, const BoundarySet& bc);
void apply_dirichlet(VectorField3D& field, const StructuredGrid3D& grid, const BoundarySet& bc);

}  // namespace maxwell::fdm
