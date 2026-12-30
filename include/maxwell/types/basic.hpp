#pragma once

#include <cmath>
#include <complex>
#include <cstddef>

namespace maxwell {

using Real = double;
using Complex = std::complex<Real>;

// 3D vector: used both for physical vectors (E, H, k, ...) and coordinates.
struct Vec3 {
    Real x = 0.0;
    Real y = 0.0;
    Real z = 0.0;

    constexpr Vec3() = default;
    constexpr Vec3(Real x_, Real y_, Real z_) : x(x_), y(y_), z(z_) {}

    constexpr Real operator[](std::size_t axis) const {
        return axis == 0 ? x : (axis == 1 ? y : z);
    }

    constexpr Real& operator[](std::size_t axis) {
        return axis == 0 ? x : (axis == 1 ? y : z);
    }

    constexpr Vec3& operator+=(const Vec3& other) {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    constexpr Vec3& operator-=(const Vec3& other) {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    constexpr Vec3& operator*=(Real s) {
        x *= s;
        y *= s;
        z *= s;
        return *this;
    }

    constexpr Vec3& operator/=(Real s) {
        x /= s;
        y /= s;
        z /= s;
        return *this;
    }
};

[[nodiscard]] constexpr Vec3 operator+(Vec3 a, const Vec3& b) { return a += b; }
[[nodiscard]] constexpr Vec3 operator-(Vec3 a, const Vec3& b) { return a -= b; }
[[nodiscard]] constexpr Vec3 operator-(const Vec3& a) { return {-a.x, -a.y, -a.z}; }
[[nodiscard]] constexpr Vec3 operator*(Vec3 a, Real s) { return a *= s; }
[[nodiscard]] constexpr Vec3 operator*(Real s, Vec3 a) { return a *= s; }
[[nodiscard]] constexpr Vec3 operator/(Vec3 a, Real s) { return a /= s; }

[[nodiscard]] constexpr Real dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

[[nodiscard]] constexpr Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

[[nodiscard]] constexpr Real norm2(const Vec3& v) { return dot(v, v); }
[[nodiscard]] inline Real norm(const Vec3& v) { return std::sqrt(norm2(v)); }

// Multi-index of a node in a 3D grid.
struct Index3D {
    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t k = 0;

    constexpr Index3D() = default;
    constexpr Index3D(std::size_t i_, std::size_t j_, std::size_t k_) : i(i_), j(j_), k(k_) {}

    constexpr bool operator==(const Index3D&) const = default;
};

}  // namespace maxwell
