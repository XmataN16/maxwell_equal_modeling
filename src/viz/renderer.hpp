#pragma once

#include <cstddef>

#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/viz/camera.hpp"
#include "maxwell/viz/gl.hpp"

namespace maxwell::viz {

// Draws the simulation domain: a glass box, floor grid, bounding edges and an axis triad.
// The grid is centered at the origin and scaled so its largest side is 1.7 world units.
// X axis is red, Y is green, Z is blue.
class Renderer {
public:
    explicit Renderer(const StructuredGrid3D& grid);
    ~Renderer();

    Renderer(const Renderer&) = delete;
    Renderer& operator=(const Renderer&) = delete;

    void render(const OrbitCamera& camera, int framebuffer_width, int framebuffer_height);

private:
    void build_scene(const StructuredGrid3D& grid);
    void destroy() noexcept;

    GLuint vao_ = 0;
    GLuint vbo_ = 0;
    GLuint background_program_ = 0;
    GLuint color_program_ = 0;
    GLint color_view_proj_ = -1;
    std::size_t triangle_vertex_count_ = 0;
    std::size_t line_vertex_count_ = 0;
};

}  // namespace maxwell::viz
