#pragma once

#include <cstddef>

#include "maxwell/types/basic.hpp"
#include "maxwell/types/grid_types.hpp"

namespace maxwell {

// Uniform (equidistant) structured 3D grid.
// Node (i, j, k) has coordinates origin + (i*dx, j*dy, k*dz).
//
// The grid stores nodes, not cells:
//   * extent() = (nx-1)*dx, ...  -- distance between the first and last node;
//   * a periodic axis with nx nodes has period nx*dx.
class StructuredGrid3D {
public:
    StructuredGrid3D() = default;

    StructuredGrid3D(const GridShape& shape, const GridSpacing& spacing,
                     const Vec3& origin = {0.0, 0.0, 0.0});

    // Builds a grid over a box.
    // include_endpoints = true  (default): nodes lie exactly on [min, max],
    //                                         h = (max - min) / (n - 1).
    // include_endpoints = false:            h = (max - min) / n, the last node
    //                                         is at max - h (cell-type grid,
    //                                         convenient for periodic axes).
    [[nodiscard]] static StructuredGrid3D from_bounds(const GridShape& shape, const Box3D& bounds,
                                                      bool include_endpoints = true);

    [[nodiscard]] const GridShape& shape() const noexcept { return shape_; }
    [[nodiscard]] const GridSpacing& spacing() const noexcept { return spacing_; }
    [[nodiscard]] const Vec3& origin() const noexcept { return origin_; }

    [[nodiscard]] std::size_t nx() const noexcept { return shape_.nx; }
    [[nodiscard]] std::size_t ny() const noexcept { return shape_.ny; }
    [[nodiscard]] std::size_t nz() const noexcept { return shape_.nz; }
    [[nodiscard]] std::size_t size() const noexcept { return shape_.size(); }
    [[nodiscard]] bool empty() const noexcept { return shape_.empty(); }

    [[nodiscard]] Real dx() const noexcept { return spacing_.dx; }
    [[nodiscard]] Real dy() const noexcept { return spacing_.dy; }
    [[nodiscard]] Real dz() const noexcept { return spacing_.dz; }

    // Extent between the first and the last node: ((nx-1)*dx, (ny-1)*dy, (nz-1)*dz).
    [[nodiscard]] Vec3 extent() const noexcept;

    // Bounding box of the grid nodes.
    [[nodiscard]] Box3D bounds() const noexcept;

    [[nodiscard]] Real cell_volume() const noexcept { return dx() * dy() * dz(); }

    [[nodiscard]] bool contains(std::size_t i, std::size_t j, std::size_t k) const noexcept {
        return i < shape_.nx && j < shape_.ny && k < shape_.nz;
    }

    // Flat index, i is the fastest index.
    [[nodiscard]] std::size_t index(std::size_t i, std::size_t j, std::size_t k) const noexcept {
        return i + shape_.nx * (j + shape_.ny * k);
    }

    [[nodiscard]] Real x(std::size_t i) const noexcept { return origin_.x + static_cast<Real>(i) * spacing_.dx; }
    [[nodiscard]] Real y(std::size_t j) const noexcept { return origin_.y + static_cast<Real>(j) * spacing_.dy; }
    [[nodiscard]] Real z(std::size_t k) const noexcept { return origin_.z + static_cast<Real>(k) * spacing_.dz; }

    [[nodiscard]] Vec3 coordinate(std::size_t i, std::size_t j, std::size_t k) const noexcept {
        return {x(i), y(j), z(k)};
    }

    void validate() const;

private:
    GridShape shape_{};
    GridSpacing spacing_{};
    Vec3 origin_{};
};

// Positive modulo: wraps an integer index into [0, n).
[[nodiscard]] inline std::size_t wrap_index(std::ptrdiff_t index, std::size_t n) noexcept {
    const auto m = static_cast<std::ptrdiff_t>(n);
    const std::ptrdiff_t wrapped = ((index % m) + m) % m;
    return static_cast<std::size_t>(wrapped);
}

}  // namespace maxwell
