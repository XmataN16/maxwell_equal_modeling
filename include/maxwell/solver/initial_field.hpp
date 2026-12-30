#pragma once

#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/types/field.hpp"
#include "maxwell/types/problem.hpp"

namespace maxwell {

// Evaluates a FieldInitializer on the grid nodes.
// Throws std::invalid_argument if the profile is incompatible (e.g. PointSource
// for a vector field, non-positive Gaussian width) or if a loaded binary field
// has a different shape.
[[nodiscard]] ScalarField3D make_scalar_field(const FieldInitializer& init,
                                              const StructuredGrid3D& grid);

[[nodiscard]] VectorField3D make_vector_field(const FieldInitializer& init,
                                              const StructuredGrid3D& grid);

}  // namespace maxwell
