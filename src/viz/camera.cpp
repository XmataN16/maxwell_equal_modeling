#include "maxwell/viz/camera.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace maxwell::viz {

Mat4 Mat4::identity() noexcept {
    Mat4 result;
    result.at(0, 0) = 1.0;
    result.at(1, 1) = 1.0;
    result.at(2, 2) = 1.0;
    result.at(3, 3) = 1.0;
    return result;
}

Mat4 operator*(const Mat4& a, const Mat4& b) noexcept {
    Mat4 result;
    for (int col = 0; col < 4; ++col) {
        for (int row = 0; row < 4; ++row) {
            Real sum = 0.0;
            for (int k = 0; k < 4; ++k) sum += a.at(row, k) * b.at(k, col);
            result.at(row, col) = sum;
        }
    }
    return result;
}

Mat4 look_at(const Vec3& eye, const Vec3& center, const Vec3& up) {
    const Vec3 forward_raw = center - eye;
    const Real forward_len = norm(forward_raw);
    if (!(forward_len > 1e-12)) {
        throw std::invalid_argument("look_at: eye and center must be distinct");
    }
    const Vec3 forward = forward_raw / forward_len;

    const Vec3 right_raw = cross(forward, up);
    const Real right_len = norm(right_raw);
    if (!(right_len > 1e-12)) {
        throw std::invalid_argument("look_at: up vector must not be parallel to the view direction");
    }
    const Vec3 right = right_raw / right_len;
    const Vec3 camera_up = cross(right, forward);

    Mat4 result = Mat4::identity();
    result.at(0, 0) = right.x;
    result.at(0, 1) = right.y;
    result.at(0, 2) = right.z;
    result.at(0, 3) = -dot(right, eye);

    result.at(1, 0) = camera_up.x;
    result.at(1, 1) = camera_up.y;
    result.at(1, 2) = camera_up.z;
    result.at(1, 3) = -dot(camera_up, eye);

    result.at(2, 0) = -forward.x;
    result.at(2, 1) = -forward.y;
    result.at(2, 2) = -forward.z;
    result.at(2, 3) = dot(forward, eye);
    return result;
}

Mat4 perspective(Real fov_y_radians, Real aspect, Real near_plane, Real far_plane) {
    if (!(fov_y_radians > 0.0) || !(fov_y_radians < std::numbers::pi)) {
        throw std::invalid_argument("perspective: fov_y must be in (0, pi)");
    }
    if (!(aspect > 0.0)) {
        throw std::invalid_argument("perspective: aspect must be > 0");
    }
    if (!(near_plane > 0.0) || !(far_plane > near_plane)) {
        throw std::invalid_argument("perspective: require 0 < near_plane < far_plane");
    }

    const Real f = 1.0 / std::tan(fov_y_radians * 0.5);
    Mat4 result;
    result.at(0, 0) = f / aspect;
    result.at(1, 1) = f;
    result.at(2, 2) = (far_plane + near_plane) / (near_plane - far_plane);
    result.at(2, 3) = 2.0 * far_plane * near_plane / (near_plane - far_plane);
    result.at(3, 2) = -1.0;
    return result;
}

void OrbitCamera::orbit(Real dx_pixels, Real dy_pixels) noexcept {
    yaw = std::remainder(yaw - dx_pixels * kOrbitSensitivity, 2.0 * std::numbers::pi);
    pitch = std::clamp(pitch + dy_pixels * kOrbitSensitivity, -kMaxPitch, kMaxPitch);
}

void OrbitCamera::pan(Real dx_pixels, Real dy_pixels, Real viewport_height) {
    if (!(viewport_height > 0.0)) {
        throw std::invalid_argument("OrbitCamera::pan: viewport_height must be > 0");
    }
    const Vec3 to_eye = eye() - target;
    const Vec3 forward = -to_eye / norm(to_eye);
    const Vec3 world_up{0.0, 0.0, 1.0};
    const Vec3 right = cross(forward, world_up) / norm(cross(forward, world_up));
    const Vec3 camera_up = cross(right, forward);

    const Real world_per_pixel =
        2.0 * distance * std::tan(fov_y * 0.5) / viewport_height;
    target += right * (-dx_pixels * world_per_pixel) + camera_up * (dy_pixels * world_per_pixel);

    const Real distance_from_origin = norm(target);
    if (distance_from_origin > kMaxPanDistance) {
        target *= kMaxPanDistance / distance_from_origin;
    }
}

void OrbitCamera::zoom(Real wheel_delta) noexcept {
    distance = std::clamp(distance * std::exp(-wheel_delta * kZoomSensitivity), kMinDistance,
                          kMaxDistance);
}

void OrbitCamera::reset() noexcept {
    target = {};
    distance = kDefaultDistance;
    yaw = kDefaultYaw;
    pitch = kDefaultPitch;
}

Vec3 OrbitCamera::eye() const noexcept {
    const Real cos_pitch = std::cos(pitch);
    return target + Vec3{cos_pitch * std::cos(yaw), cos_pitch * std::sin(yaw), std::sin(pitch)} *
                        distance;
}

Mat4 OrbitCamera::view() const {
    return look_at(eye(), target, Vec3{0.0, 0.0, 1.0});
}

Mat4 OrbitCamera::projection() const {
    return perspective(fov_y, aspect, near_plane, far_plane);
}

Mat4 OrbitCamera::view_projection() const { return projection() * view(); }

}  // namespace maxwell::viz
