#pragma once

#include <array>

#include "maxwell/types/basic.hpp"

namespace maxwell::viz {

// 4x4 matrix stored in column-major order (ready for glUniformMatrix4fv with transpose = GL_FALSE).
struct Mat4 {
    std::array<Real, 16> values{};

    [[nodiscard]] Real& at(int row, int col) noexcept {
        return values[static_cast<std::size_t>(col) * 4 + static_cast<std::size_t>(row)];
    }
    [[nodiscard]] Real at(int row, int col) const noexcept {
        return values[static_cast<std::size_t>(col) * 4 + static_cast<std::size_t>(row)];
    }

    [[nodiscard]] static Mat4 identity() noexcept;
};

[[nodiscard]] Mat4 operator*(const Mat4& a, const Mat4& b) noexcept;

// Right-handed look-at matrix: the camera looks from eye towards center, up is world up.
[[nodiscard]] Mat4 look_at(const Vec3& eye, const Vec3& center, const Vec3& up);

// Right-handed perspective projection with OpenGL clip depth in [-1, 1].
[[nodiscard]] Mat4 perspective(Real fov_y_radians, Real aspect, Real near_plane, Real far_plane);

// Orbit camera around a target point; the world up axis is +Z.
// Angles: yaw around +Z, pitch above the XY plane.
struct OrbitCamera {
    static constexpr Real kDefaultDistance = 4.2;
    static constexpr Real kDefaultYaw = -0.95;
    static constexpr Real kDefaultPitch = 0.42;
    static constexpr Real kMinDistance = 1.2;
    static constexpr Real kMaxDistance = 25.0;
    static constexpr Real kMaxPitch = 1.45;
    static constexpr Real kMaxPanDistance = 2.0;
    static constexpr Real kOrbitSensitivity = 0.008;
    static constexpr Real kZoomSensitivity = 0.10;

    Vec3 target{};
    Real distance = kDefaultDistance;
    Real yaw = kDefaultYaw;
    Real pitch = kDefaultPitch;
    Real fov_y = 0.78;
    Real near_plane = 0.1;
    Real far_plane = 100.0;
    Real aspect = 1.6;

    // Orbit by a mouse drag in pixels (screen y grows downwards).
    void orbit(Real dx_pixels, Real dy_pixels) noexcept;

    // Pan the target in the camera plane; dx/dy are in pixels, viewport_height in pixels.
    void pan(Real dx_pixels, Real dy_pixels, Real viewport_height);

    // Zoom by mouse wheel delta (positive zooms in).
    void zoom(Real wheel_delta) noexcept;

    // Restore the default orientation and target, preserving lens parameters and aspect.
    void reset() noexcept;

    [[nodiscard]] Vec3 eye() const noexcept;
    [[nodiscard]] Mat4 view() const;
    [[nodiscard]] Mat4 projection() const;
    [[nodiscard]] Mat4 view_projection() const;
};

}  // namespace maxwell::viz
