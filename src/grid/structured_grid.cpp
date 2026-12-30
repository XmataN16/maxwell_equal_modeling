#include "maxwell/grid/structured_grid.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace maxwell {

namespace {

void require_positive_finite(Real value, const char* name) {
    if (!std::isfinite(value) || !(value > 0.0)) {
        throw std::invalid_argument(std::string("StructuredGrid3D: ") + name +
                                    " must be finite and > 0");
    }
}

void require_finite(const Vec3& value, const char* name) {
    if (!std::isfinite(value.x) || !std::isfinite(value.y) || !std::isfinite(value.z)) {
        throw std::invalid_argument(std::string("StructuredGrid3D: ") + name + " must be finite");
    }
}

}  // namespace

StructuredGrid3D::StructuredGrid3D(const GridShape& shape, const GridSpacing& spacing,
                                   const Vec3& origin)
    : shape_(shape), spacing_(spacing), origin_(origin) {
    validate();
}

StructuredGrid3D StructuredGrid3D::from_bounds(const GridShape& shape, const Box3D& bounds,
                                               bool include_endpoints) {
    if (shape.empty()) {
        throw std::invalid_argument("StructuredGrid3D::from_bounds: grid shape must be non-empty");
    }

    const Vec3 size = bounds.size();
    if (size.x < 0.0 || size.y < 0.0 || size.z < 0.0) {
        throw std::invalid_argument("StructuredGrid3D::from_bounds: box max must be >= min");
    }

    const Real divisor_x = include_endpoints ? static_cast<Real>(shape.nx - 1) : static_cast<Real>(shape.nx);
    const Real divisor_y = include_endpoints ? static_cast<Real>(shape.ny - 1) : static_cast<Real>(shape.ny);
    const Real divisor_z = include_endpoints ? static_cast<Real>(shape.nz - 1) : static_cast<Real>(shape.nz);

    if (include_endpoints && (shape.nx < 2 || shape.ny < 2 || shape.nz < 2)) {
        throw std::invalid_argument(
            "StructuredGrid3D::from_bounds: at least 2 nodes per axis are required when "
            "endpoints are included");
    }

    const GridSpacing spacing{size.x / divisor_x, size.y / divisor_y, size.z / divisor_z};
    return StructuredGrid3D(shape, spacing, bounds.min);
}

Vec3 StructuredGrid3D::extent() const noexcept {
    return {static_cast<Real>(shape_.nx - 1) * spacing_.dx,
            static_cast<Real>(shape_.ny - 1) * spacing_.dy,
            static_cast<Real>(shape_.nz - 1) * spacing_.dz};
}

Box3D StructuredGrid3D::bounds() const noexcept {
    return {origin_, origin_ + extent()};
}

void StructuredGrid3D::validate() const {
    if (shape_.empty()) {
        throw std::invalid_argument("StructuredGrid3D: grid shape must be non-empty");
    }
    require_positive_finite(spacing_.dx, "dx");
    require_positive_finite(spacing_.dy, "dy");
    require_positive_finite(spacing_.dz, "dz");
    require_finite(origin_, "origin");
}

}  // namespace maxwell
