#pragma once

#include <cstddef>

#include "maxwell/fdm/boundary_ops.hpp"
#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/types/boundary.hpp"
#include "maxwell/types/field.hpp"

// Second-order central finite differences on a uniform node-centered grid.
//
// Boundary rules for derivatives along an axis:
//   Periodic  : indices wrap around.
//   Neumann   : ghost node mirrors the boundary node, so the coordinate
//               derivative equals the prescribed value on the face.
//   Dirichlet : second-order one-sided stencil at the face node.
//   Absorbing : not supported by these static operators (throws).
namespace maxwell::fdm {

// Derivative along `axis` (0 = x, 1 = y, 2 = z) at node (i, j, k).
// Preconditions: f.shape() == grid.shape(), node is inside the grid, axis < 3.
// Throws std::invalid_argument on unsupported boundary types or too few nodes.
[[nodiscard]] Real d1_at(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j,
                         std::size_t k, const StructuredGrid3D& grid, const BoundarySet& bc);

[[nodiscard]] Real d2_at(const ScalarField3D& f, std::size_t axis, std::size_t i, std::size_t j,
                         std::size_t k, const StructuredGrid3D& grid, const BoundarySet& bc);

// Whole-field first/second derivative along `axis`.
[[nodiscard]] ScalarField3D first_derivative(const ScalarField3D& f, std::size_t axis,
                                             const StructuredGrid3D& grid, const BoundarySet& bc);

[[nodiscard]] ScalarField3D second_derivative(const ScalarField3D& f, std::size_t axis,
                                              const StructuredGrid3D& grid, const BoundarySet& bc);

// Vector differential operators (all allocate a new field).
[[nodiscard]] VectorField3D gradient(const ScalarField3D& f, const StructuredGrid3D& grid,
                                     const BoundarySet& bc);

[[nodiscard]] ScalarField3D divergence(const VectorField3D& v, const StructuredGrid3D& grid,
                                       const BoundarySet& bc);

[[nodiscard]] VectorField3D curl(const VectorField3D& v, const StructuredGrid3D& grid,
                                 const BoundarySet& bc);

[[nodiscard]] ScalarField3D laplacian(const ScalarField3D& f, const StructuredGrid3D& grid,
                                      const BoundarySet& bc);

}  // namespace maxwell::fdm
