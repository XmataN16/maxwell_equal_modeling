#include <array>
#include <cmath>
#include <filesystem>
#include <initializer_list>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "maxwell/viz/camera.hpp"
#include "maxwell/viz/viewer.hpp"
#include "test_framework.hpp"

using namespace maxwell;
using namespace maxwell::viz;

namespace {

std::array<Real, 4> transform(const Mat4& m, const std::array<Real, 4>& v) {
    std::array<Real, 4> result{};
    for (int row = 0; row < 4; ++row) {
        for (int col = 0; col < 4; ++col) result[static_cast<std::size_t>(row)] +=
            m.at(row, col) * v[static_cast<std::size_t>(col)];
    }
    return result;
}

ViewerArgs parse_args(std::initializer_list<std::string> list) {
    std::vector<std::string> storage(list);
    std::vector<char*> argv;
    argv.reserve(storage.size());
    for (std::string& arg : storage) argv.push_back(arg.data());
    return parse_viewer_args(static_cast<int>(argv.size()), argv.data());
}

}  // namespace

TEST_CASE(camera_orbit_zoom_and_reset) {
    OrbitCamera camera;
    CHECK_NEAR(camera.distance, OrbitCamera::kDefaultDistance, 0.0);
    CHECK_NEAR(camera.yaw, OrbitCamera::kDefaultYaw, 0.0);
    CHECK_NEAR(camera.pitch, OrbitCamera::kDefaultPitch, 0.0);
    CHECK_NEAR(norm(camera.eye()), camera.distance, 1e-12);

    camera.yaw = 0.0;
    camera.pitch = 0.0;
    camera.distance = 5.0;
    const Vec3 front = camera.eye();
    CHECK_NEAR(front.x, 5.0, 1e-12);
    CHECK_NEAR(front.y, 0.0, 1e-12);
    CHECK_NEAR(front.z, 0.0, 1e-12);

    camera.orbit(100.0, 0.0);
    CHECK_NEAR(camera.yaw, -OrbitCamera::kOrbitSensitivity * 100.0, 1e-12);
    camera.orbit(0.0, 1.0e6);
    CHECK_NEAR(camera.pitch, OrbitCamera::kMaxPitch, 0.0);
    camera.orbit(0.0, -2.0e6);
    CHECK_NEAR(camera.pitch, -OrbitCamera::kMaxPitch, 0.0);

    camera.reset();
    camera.fov_y = 0.7;
    camera.aspect = 1.25;
    const Real before_zoom = camera.distance;
    camera.zoom(1.0);
    CHECK_NEAR(camera.distance, before_zoom * std::exp(-OrbitCamera::kZoomSensitivity), 1e-12);
    camera.zoom(1000.0);
    CHECK_NEAR(camera.distance, OrbitCamera::kMinDistance, 0.0);
    camera.zoom(-1000.0);
    CHECK_NEAR(camera.distance, OrbitCamera::kMaxDistance, 0.0);

    camera.yaw = 1.0;
    camera.pitch = -1.0;
    camera.target = {0.5, 0.0, 0.0};
    camera.reset();
    CHECK_NEAR(camera.distance, OrbitCamera::kDefaultDistance, 0.0);
    CHECK_NEAR(camera.yaw, OrbitCamera::kDefaultYaw, 0.0);
    CHECK_NEAR(camera.pitch, OrbitCamera::kDefaultPitch, 0.0);
    CHECK_NEAR(norm(camera.target), 0.0, 0.0);
    CHECK_NEAR(camera.fov_y, 0.7, 0.0);
    CHECK_NEAR(camera.aspect, 1.25, 0.0);
}

TEST_CASE(camera_pan) {
    OrbitCamera camera;
    camera.target = {};
    CHECK_THROWS_AS(camera.pan(1.0, 1.0, 0.0), std::invalid_argument);
    CHECK_THROWS_AS(camera.pan(1.0, 1.0, -10.0), std::invalid_argument);

    camera.pan(120.0, -60.0, 800.0);
    CHECK(norm(camera.target) > 1e-3);
    CHECK(std::abs(camera.target.z) > 1e-3);

    camera.reset();
    camera.pan(25.0, 0.0, 800.0);
    const Vec3 right_only = camera.target;
    camera.reset();
    camera.pan(-25.0, 0.0, 800.0);
    CHECK_NEAR(camera.target.x, -right_only.x, 1e-12);
    CHECK_NEAR(camera.target.y, -right_only.y, 1e-12);
    CHECK_NEAR(camera.target.z, -right_only.z, 1e-12);

    camera.target = {5.0, 0.0, 0.0};
    camera.pan(0.0, 0.0, 800.0);
    CHECK_NEAR(norm(camera.target), OrbitCamera::kMaxPanDistance, 1e-12);
}

TEST_CASE(camera_matrices) {
    const Vec3 eye{2.0, 3.0, 4.0};
    const Vec3 center{-1.0, 0.5, 2.0};
    const Mat4 view = look_at(eye, center, Vec3{0.0, 0.0, 1.0});

    const auto eye_in_view = transform(view, {eye.x, eye.y, eye.z, 1.0});
    CHECK_NEAR(eye_in_view[0], 0.0, 1e-12);
    CHECK_NEAR(eye_in_view[1], 0.0, 1e-12);
    CHECK_NEAR(eye_in_view[2], 0.0, 1e-12);
    CHECK_NEAR(eye_in_view[3], 1.0, 1e-12);

    const auto center_in_view = transform(view, {center.x, center.y, center.z, 1.0});
    CHECK_NEAR(center_in_view[0], 0.0, 1e-12);
    CHECK_NEAR(center_in_view[1], 0.0, 1e-12);
    CHECK_NEAR(center_in_view[2], -norm(eye - center), 1e-12);
    CHECK_NEAR(center_in_view[3], 1.0, 1e-12);

    const Mat4 identity = Mat4::identity();
    const Mat4 product = view * identity;
    for (int row = 0; row < 4; ++row) {
        for (int col = 0; col < 4; ++col) CHECK_NEAR(product.at(row, col), view.at(row, col), 1e-15);
    }

    // fov = 90 degrees, aspect = 1: a point at (1, 1, -1) projects to the top-right NDC corner.
    const Mat4 projection = perspective(std::numbers::pi / 2.0, 1.0, 1.0, 11.0);
    const auto near_corner = transform(projection, {1.0, 1.0, -1.0, 1.0});
    CHECK_NEAR(near_corner[0], 1.0, 1e-12);
    CHECK_NEAR(near_corner[1], 1.0, 1e-12);
    CHECK_NEAR(near_corner[2] / near_corner[3], -1.0, 1e-12);
    CHECK_NEAR(near_corner[3], 1.0, 1e-12);

    const auto far_point = transform(projection, {0.0, 0.0, -11.0, 1.0});
    CHECK_NEAR(far_point[2] / far_point[3], 1.0, 1e-12);

    // view_projection maps the look-at target onto the view axis in clip space.
    OrbitCamera camera;
    camera.yaw = 0.0;
    camera.pitch = 0.0;
    camera.distance = 5.0;
    camera.aspect = 16.0 / 9.0;
    const auto target_clip = transform(camera.view_projection(), {0.0, 0.0, 0.0, 1.0});
    CHECK_NEAR(target_clip[0], 0.0, 1e-12);
    CHECK_NEAR(target_clip[1], 0.0, 1e-12);
    CHECK(target_clip[3] > 0.0);

    CHECK_THROWS_AS(look_at({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}),
                    std::invalid_argument);
    CHECK_THROWS_AS(look_at({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0}),
                    std::invalid_argument);
    CHECK_THROWS_AS(perspective(0.0, 1.6, 0.1, 10.0), std::invalid_argument);
    CHECK_THROWS_AS(perspective(std::numbers::pi, 1.6, 0.1, 10.0), std::invalid_argument);
    CHECK_THROWS_AS(perspective(0.8, 0.0, 0.1, 10.0), std::invalid_argument);
    CHECK_THROWS_AS(perspective(0.8, 1.6, 0.0, 10.0), std::invalid_argument);
    CHECK_THROWS_AS(perspective(0.8, 1.6, 10.0, 10.0), std::invalid_argument);
}

TEST_CASE(viewer_arguments) {
    const ViewerArgs defaults = parse_args({"maxwell_viewer", "configs/maxwell_empty.cfg"});
    CHECK(!defaults.help);
    CHECK(defaults.config_path == std::filesystem::path("configs/maxwell_empty.cfg"));
    CHECK_EQ(defaults.options.width, 1280);
    CHECK_EQ(defaults.options.height, 800);
    CHECK_EQ(defaults.options.max_frames, std::size_t{0});
    CHECK(defaults.options.screenshot.empty());

    const ViewerArgs custom = parse_args({"maxwell_viewer", "--size", "640x480", "cfg.cfg",
                                          "--frames", "3", "--screenshot", "frame.ppm"});
    CHECK_EQ(custom.options.width, 640);
    CHECK_EQ(custom.options.height, 480);
    CHECK_EQ(custom.options.max_frames, std::size_t{3});
    CHECK(custom.options.screenshot == std::filesystem::path("frame.ppm"));
    CHECK(custom.config_path == std::filesystem::path("cfg.cfg"));

    CHECK(parse_args({"maxwell_viewer", "--help"}).help);
    CHECK(parse_args({"maxwell_viewer", "-h"}).help);
    CHECK(parse_args({"maxwell_viewer", "ignored.cfg", "--help"}).help);

    CHECK_THROWS_AS(parse_args({"maxwell_viewer"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--unknown", "cfg.cfg"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "one.cfg", "two.cfg"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--size"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--frames"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--screenshot"}), std::invalid_argument);
    CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--size", ""}), std::invalid_argument);

    for (const char* bad_size : {"640", "640X480", "0x480", "479x320", "480x319", "7696x800",
                                 "800x4321", "axb", "640x480x1"}) {
        CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--size", bad_size, "cfg.cfg"}),
                        std::invalid_argument);
    }
    for (const char* bad_frames : {"0", "-1", "abc", "1.5"}) {
        CHECK_THROWS_AS(parse_args({"maxwell_viewer", "--frames", bad_frames, "cfg.cfg"}),
                        std::invalid_argument);
    }

    const std::string usage = viewer_usage("maxwell_viewer");
    CHECK(usage.find("Usage: maxwell_viewer") != std::string::npos);
    CHECK(usage.find("--size") != std::string::npos);
    CHECK(usage.find("Esc") != std::string::npos);
}
