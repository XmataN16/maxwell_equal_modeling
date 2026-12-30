#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <string_view>

namespace maxwell::viz {

struct ViewerOptions {
    int width = 1280;
    int height = 800;
    std::size_t max_frames = 0;        // 0 = run until the window is closed
    std::filesystem::path screenshot;  // optional binary PPM (P6) of the last frame
};

struct ViewerArgs {
    std::filesystem::path config_path;
    ViewerOptions options;
    bool help = false;
};

[[nodiscard]] ViewerArgs parse_viewer_args(int argc, char** argv);
[[nodiscard]] std::string viewer_usage(std::string_view program);

// Loads the problem config, initializes the solver and runs the OpenGL viewer loop.
// Throws std::exception on configuration, OpenGL or window creation errors.
void run_viewer(const std::filesystem::path& config_path, const ViewerOptions& options = {});

}  // namespace maxwell::viz
