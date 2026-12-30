#pragma once

#include <cstddef>

#include "maxwell/types/basic.hpp"

namespace maxwell {

// Number of nodes along each axis.
struct GridShape {
    std::size_t nx = 0;
    std::size_t ny = 0;
    std::size_t nz = 0;

    constexpr GridShape() = default;
    constexpr GridShape(std::size_t nx_, std::size_t ny_, std::size_t nz_)
        : nx(nx_), ny(ny_), nz(nz_) {}

    [[nodiscard]] constexpr std::size_t size() const { return nx * ny * nz; }
    [[nodiscard]] constexpr bool empty() const { return nx == 0 || ny == 0 || nz == 0; }

    constexpr bool operator==(const GridShape&) const = default;
};

// Grid step along each axis.
struct GridSpacing {
    Real dx = 0.0;
    Real dy = 0.0;
    Real dz = 0.0;

    constexpr GridSpacing() = default;
    constexpr GridSpacing(Real dx_, Real dy_, Real dz_) : dx(dx_), dy(dy_), dz(dz_) {}

    constexpr Real operator[](std::size_t axis) const {
        return axis == 0 ? dx : (axis == 1 ? dy : dz);
    }

    constexpr bool operator==(const GridSpacing&) const = default;
};

// Axis-aligned rectangular box [min, max]^3.
struct Box3D {
    Vec3 min{};
    Vec3 max{};

    constexpr Vec3 size() const { return max - min; }
    constexpr Vec3 center() const { return (min + max) * 0.5; }
};

}  // namespace maxwell
