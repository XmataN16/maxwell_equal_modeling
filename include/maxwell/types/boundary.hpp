#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

#include "maxwell/types/basic.hpp"

namespace maxwell {

enum class Face : std::size_t {
    XMin = 0,
    XMax = 1,
    YMin = 2,
    YMax = 3,
    ZMin = 4,
    ZMax = 5,
};

inline constexpr std::array<Face, 6> all_faces = {
    Face::XMin, Face::XMax, Face::YMin, Face::YMax, Face::ZMin, Face::ZMax};

enum class BoundaryType {
    Dirichlet,  // field value is prescribed on the face
    Neumann,    // normal derivative is prescribed on the face
    Periodic,   // opposite faces are identified
    Absorbing,  // non-reflecting boundary (implemented by time-dependent solvers)
};

struct BoundaryCondition {
    BoundaryType type = BoundaryType::Dirichlet;
    Real value = 0.0;  // used by Dirichlet and Neumann

    constexpr bool operator==(const BoundaryCondition&) const = default;
};

[[nodiscard]] constexpr std::size_t axis_of(Face face) {
    return static_cast<std::size_t>(face) / 2;
}

[[nodiscard]] constexpr bool is_low_face(Face face) {
    return static_cast<std::size_t>(face) % 2 == 0;
}

[[nodiscard]] constexpr Face low_face(std::size_t axis) {
    return static_cast<Face>(axis * 2);
}

[[nodiscard]] constexpr Face high_face(std::size_t axis) {
    return static_cast<Face>(axis * 2 + 1);
}

[[nodiscard]] constexpr std::string_view to_string(BoundaryType type) {
    switch (type) {
        case BoundaryType::Dirichlet: return "dirichlet";
        case BoundaryType::Neumann: return "neumann";
        case BoundaryType::Periodic: return "periodic";
        case BoundaryType::Absorbing: return "absorbing";
    }
    return "unknown";
}

[[nodiscard]] constexpr BoundaryType boundary_type_from_string(std::string_view text) {
    if (text == "dirichlet") return BoundaryType::Dirichlet;
    if (text == "neumann") return BoundaryType::Neumann;
    if (text == "periodic") return BoundaryType::Periodic;
    if (text == "absorbing") return BoundaryType::Absorbing;
    throw std::invalid_argument("unknown boundary type: " + std::string(text));
}

// Boundary conditions for the six faces of a rectangular domain.
class BoundarySet {
public:
    BoundarySet() = default;  // all faces: homogeneous Dirichlet

    static BoundarySet all(BoundaryType type, Real value = 0.0) {
        BoundarySet set;
        set.faces_.fill(BoundaryCondition{type, value});
        return set;
    }

    static BoundarySet dirichlet(Real value = 0.0) { return all(BoundaryType::Dirichlet, value); }
    static BoundarySet neumann(Real value = 0.0) { return all(BoundaryType::Neumann, value); }
    static BoundarySet periodic() { return all(BoundaryType::Periodic, 0.0); }

    [[nodiscard]] BoundaryCondition& operator[](Face face) {
        return faces_[static_cast<std::size_t>(face)];
    }

    [[nodiscard]] const BoundaryCondition& operator[](Face face) const {
        return faces_[static_cast<std::size_t>(face)];
    }

    [[nodiscard]] bool periodic_axis(std::size_t axis) const {
        return (*this)[low_face(axis)].type == BoundaryType::Periodic &&
               (*this)[high_face(axis)].type == BoundaryType::Periodic;
    }

    [[nodiscard]] bool fully_periodic() const {
        return periodic_axis(0) && periodic_axis(1) && periodic_axis(2);
    }

    [[nodiscard]] bool operator==(const BoundarySet&) const = default;

    // Checks that opposite faces are either both periodic or both non-periodic
    // and that all values are finite.
    void validate() const {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& lo = (*this)[low_face(axis)];
            const auto& hi = (*this)[high_face(axis)];
            const bool lo_periodic = lo.type == BoundaryType::Periodic;
            const bool hi_periodic = hi.type == BoundaryType::Periodic;
            if (lo_periodic != hi_periodic) {
                throw std::invalid_argument(
                    "periodic boundary condition must be set on both opposite faces of an axis");
            }
            if (!std::isfinite(lo.value) || !std::isfinite(hi.value)) {
                throw std::invalid_argument("boundary condition value must be finite");
            }
        }
    }

private:
    std::array<BoundaryCondition, 6> faces_{};
};

}  // namespace maxwell
