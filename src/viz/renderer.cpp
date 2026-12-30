#include "renderer.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

namespace maxwell::viz {

namespace {

struct Vertex {
    float x;
    float y;
    float z;
    float r;
    float g;
    float b;
    float a;
};

using Color = std::array<float, 4>;

const char* const kBackgroundVertexShader = R"GLSL(
#version 330 core
out vec2 v_uv;

void main() {
    vec2 pos = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
    v_uv = pos;
    gl_Position = vec4(pos * 2.0 - 1.0, 0.0, 1.0);
}
)GLSL";

const char* const kBackgroundFragmentShader = R"GLSL(
#version 330 core
in vec2 v_uv;
out vec4 fragment_color;

void main() {
    vec3 bottom = vec3(0.016, 0.020, 0.032);
    vec3 top = vec3(0.060, 0.080, 0.125);
    vec3 color = mix(bottom, top, clamp(v_uv.y, 0.0, 1.0));
    float d = length(v_uv - vec2(0.5));
    color += vec3(0.030, 0.045, 0.070) * smoothstep(0.65, 0.0, d);
    color *= 1.0 - 0.28 * smoothstep(0.35, 0.85, d);
    fragment_color = vec4(color, 1.0);
}
)GLSL";

const char* const kColorVertexShader = R"GLSL(
#version 330 core
layout(location = 0) in vec3 a_position;
layout(location = 1) in vec4 a_color;

uniform mat4 u_view_proj;

out vec4 v_color;

void main() {
    gl_Position = u_view_proj * vec4(a_position, 1.0);
    v_color = a_color;
}
)GLSL";

const char* const kColorFragmentShader = R"GLSL(
#version 330 core
in vec4 v_color;
out vec4 fragment_color;

void main() {
    fragment_color = v_color;
}
)GLSL";

std::string shader_log(GLuint shader) {
    GLint length = 0;
    gl::glGetShaderiv(shader, GL_INFO_LOG_LENGTH, &length);
    std::string log(static_cast<std::size_t>(std::max(length, 0)), '\0');
    if (log.empty()) return {};
    GLsizei written = 0;
    gl::glGetShaderInfoLog(shader, static_cast<GLsizei>(log.size()), &written, log.data());
    const auto count = static_cast<std::size_t>(
        std::clamp<int>(written, 0, static_cast<int>(log.size())));
    log.resize(count);
    return log;
}

std::string program_log(GLuint program) {
    GLint length = 0;
    gl::glGetProgramiv(program, GL_INFO_LOG_LENGTH, &length);
    std::string log(static_cast<std::size_t>(std::max(length, 0)), '\0');
    if (log.empty()) return {};
    GLsizei written = 0;
    gl::glGetProgramInfoLog(program, static_cast<GLsizei>(log.size()), &written, log.data());
    const auto count = static_cast<std::size_t>(
        std::clamp<int>(written, 0, static_cast<int>(log.size())));
    log.resize(count);
    return log;
}

GLuint compile_shader(GLenum type, const char* source) {
    const GLuint shader = gl::glCreateShader(type);
    if (shader == 0) throw std::runtime_error("OpenGL: failed to create a shader object");

    const GLchar* sources[] = {source};
    gl::glShaderSource(shader, 1, sources, nullptr);
    gl::glCompileShader(shader);

    GLint status = GL_FALSE;
    gl::glGetShaderiv(shader, GL_COMPILE_STATUS, &status);
    if (status != GL_TRUE) {
        const std::string log = shader_log(shader);
        gl::glDeleteShader(shader);
        throw std::runtime_error("OpenGL shader compilation failed" +
                                 (log.empty() ? std::string() : ": " + log));
    }
    return shader;
}

GLuint link_program(const char* vertex_source, const char* fragment_source) {
    GLuint vertex_shader = 0;
    GLuint fragment_shader = 0;
    GLuint program = 0;

    try {
        vertex_shader = compile_shader(GL_VERTEX_SHADER, vertex_source);
        fragment_shader = compile_shader(GL_FRAGMENT_SHADER, fragment_source);
        program = gl::glCreateProgram();
        if (program == 0) throw std::runtime_error("OpenGL: failed to create a program object");

        gl::glAttachShader(program, vertex_shader);
        gl::glAttachShader(program, fragment_shader);
        gl::glLinkProgram(program);

        GLint status = GL_FALSE;
        gl::glGetProgramiv(program, GL_LINK_STATUS, &status);
        if (status != GL_TRUE) {
            const std::string log = program_log(program);
            throw std::runtime_error("OpenGL program linking failed" +
                                     (log.empty() ? std::string() : ": " + log));
        }
    } catch (...) {
        if (program != 0) gl::glDeleteProgram(program);
        if (fragment_shader != 0) gl::glDeleteShader(fragment_shader);
        if (vertex_shader != 0) gl::glDeleteShader(vertex_shader);
        throw;
    }

    gl::glDeleteShader(fragment_shader);
    gl::glDeleteShader(vertex_shader);
    return program;
}

void append_vertex(std::vector<Vertex>& out, const Vec3& p, const Color& c) {
    out.push_back(Vertex{static_cast<float>(p.x), static_cast<float>(p.y),
                         static_cast<float>(p.z), c[0], c[1], c[2], c[3]});
}

void append_line(std::vector<Vertex>& out, const Vec3& a, const Vec3& b, const Color& color) {
    append_vertex(out, a, color);
    append_vertex(out, b, color);
}

void append_triangle(std::vector<Vertex>& out, const Vec3& a, const Vec3& b, const Vec3& c,
                     const Color& color) {
    append_vertex(out, a, color);
    append_vertex(out, b, color);
    append_vertex(out, c, color);
}

void append_quad(std::vector<Vertex>& out, const Vec3& a, const Vec3& b, const Vec3& c,
                 const Vec3& d, const Color& color) {
    append_triangle(out, a, b, c, color);
    append_triangle(out, a, c, d, color);
}

void append_arrow(std::vector<Vertex>& out, const Vec3& start, const Vec3& direction,
                  const Vec3& wing_direction, const Color& color) {
    constexpr Real kLength = 0.42;
    constexpr Real kHeadLength = 0.10;
    constexpr Real kWingHalfWidth = 0.055;

    const Vec3 tip = start + direction * kLength;
    const Vec3 head_base = tip - direction * kHeadLength;
    append_line(out, start, tip, color);
    append_line(out, tip, head_base + wing_direction * kWingHalfWidth, color);
    append_line(out, tip, head_base - wing_direction * kWingHalfWidth, color);
}

}  // namespace

Renderer::Renderer(const StructuredGrid3D& grid) {
    try {
        background_program_ = link_program(kBackgroundVertexShader, kBackgroundFragmentShader);
        color_program_ = link_program(kColorVertexShader, kColorFragmentShader);
        color_view_proj_ = gl::glGetUniformLocation(color_program_, "u_view_proj");
        if (color_view_proj_ < 0) {
            throw std::runtime_error("OpenGL: uniform u_view_proj was not found");
        }
        while (gl::glGetError() != GL_NO_ERROR) {
        }
        build_scene(grid);
        if (gl::glGetError() != GL_NO_ERROR) {
            throw std::runtime_error("OpenGL error while creating scene resources");
        }
    } catch (...) {
        destroy();
        throw;
    }
}

Renderer::~Renderer() { destroy(); }

void Renderer::destroy() noexcept {
    if (vbo_ != 0) {
        gl::glDeleteBuffers(1, &vbo_);
        vbo_ = 0;
    }
    if (vao_ != 0) {
        gl::glDeleteVertexArrays(1, &vao_);
        vao_ = 0;
    }
    if (color_program_ != 0) {
        gl::glDeleteProgram(color_program_);
        color_program_ = 0;
    }
    if (background_program_ != 0) {
        gl::glDeleteProgram(background_program_);
        background_program_ = 0;
    }
}

void Renderer::build_scene(const StructuredGrid3D& grid) {
    const Box3D bounds = grid.bounds();
    const Vec3 size = bounds.size();
    const Real max_size = std::max({size.x, size.y, size.z});
    if (!(max_size > 0.0)) {
        throw std::invalid_argument("Renderer: grid must have a positive extent");
    }

    // Normalize so the largest side is 1.7 world units and the domain is centered at the origin.
    const Real scale = 1.7 / max_size;
    const float hx = static_cast<float>(0.5 * size.x * scale);
    const float hy = static_cast<float>(0.5 * size.y * scale);
    const float hz = static_cast<float>(0.5 * size.z * scale);

    const auto point = [hx, hy, hz](float sx, float sy, float sz) -> Vec3 {
        return {static_cast<Real>(sx * hx), static_cast<Real>(sy * hy),
                static_cast<Real>(sz * hz)};
    };

    std::vector<Vertex> triangles;
    std::vector<Vertex> lines;

    // Translucent faces of the domain box.
    const Color side_glass{0.42f, 0.55f, 0.78f, 0.030f};
    const Color floor_glass{0.40f, 0.56f, 0.82f, 0.100f};
    const Color top_glass{0.42f, 0.55f, 0.78f, 0.018f};
    append_quad(triangles, point(-1, -1, -1), point(1, -1, -1), point(1, 1, -1), point(-1, 1, -1),
                floor_glass);
    append_quad(triangles, point(-1, -1, 1), point(1, -1, 1), point(1, 1, 1), point(-1, 1, 1),
                top_glass);
    append_quad(triangles, point(-1, -1, -1), point(-1, 1, -1), point(-1, 1, 1), point(-1, -1, 1),
                side_glass);
    append_quad(triangles, point(1, -1, -1), point(1, 1, -1), point(1, 1, 1), point(1, -1, 1),
                side_glass);
    append_quad(triangles, point(-1, -1, -1), point(1, -1, -1), point(1, -1, 1), point(-1, -1, 1),
                side_glass);
    append_quad(triangles, point(-1, 1, -1), point(1, 1, -1), point(1, 1, 1), point(-1, 1, 1),
                side_glass);

    // Floor grid.
    constexpr int kFloorDivisions = 10;
    const Color grid_color{0.25f, 0.34f, 0.48f, 0.62f};
    for (int i = 0; i <= kFloorDivisions; ++i) {
        const float t = -1.0f + 2.0f * static_cast<float>(i) / static_cast<float>(kFloorDivisions);
        append_line(lines, point(t, -1, -1), point(t, 1, -1), grid_color);
        append_line(lines, point(-1, t, -1), point(1, t, -1), grid_color);
    }

    // Bounding box edges.
    const Color edge_color{0.62f, 0.73f, 0.90f, 1.0f};
    for (const int sy : {-1, 1}) {
        for (const int sx : {-1, 1}) {
            append_line(lines, point(static_cast<float>(sx), static_cast<float>(sy), -1.0f),
                        point(static_cast<float>(sx), static_cast<float>(sy), 1.0f), edge_color);
        }
    }
    for (const int sz : {-1, 1}) {
        const float z = static_cast<float>(sz);
        append_line(lines, point(-1.0f, -1.0f, z), point(1.0f, -1.0f, z), edge_color);
        append_line(lines, point(-1.0f, 1.0f, z), point(1.0f, 1.0f, z), edge_color);
        append_line(lines, point(-1.0f, -1.0f, z), point(-1.0f, 1.0f, z), edge_color);
        append_line(lines, point(1.0f, -1.0f, z), point(1.0f, 1.0f, z), edge_color);
    }

    // Axis triad just outside the front-left-bottom corner.
    const Color x_color{0.96f, 0.36f, 0.36f, 1.0f};
    const Color y_color{0.40f, 0.84f, 0.48f, 1.0f};
    const Color z_color{0.38f, 0.60f, 1.00f, 1.0f};
    const Vec3 axis_origin{static_cast<Real>(-hx - 0.22f), static_cast<Real>(-hy - 0.22f),
                           static_cast<Real>(-hz)};
    append_arrow(lines, axis_origin, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, x_color);
    append_arrow(lines, axis_origin, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, y_color);
    append_arrow(lines, axis_origin, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, z_color);

    std::vector<Vertex> vertices;
    vertices.reserve(triangles.size() + lines.size());
    vertices.insert(vertices.end(), triangles.begin(), triangles.end());
    vertices.insert(vertices.end(), lines.begin(), lines.end());
    triangle_vertex_count_ = triangles.size();
    line_vertex_count_ = lines.size();

    gl::glGenVertexArrays(1, &vao_);
    gl::glGenBuffers(1, &vbo_);
    if (vao_ == 0 || vbo_ == 0) {
        throw std::runtime_error("OpenGL: failed to create scene buffers");
    }
    gl::glBindVertexArray(vao_);
    gl::glBindBuffer(GL_ARRAY_BUFFER, vbo_);
    gl::glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(vertices.size() * sizeof(Vertex)),
                     vertices.data(), GL_STATIC_DRAW);
    gl::glEnableVertexAttribArray(0);
    gl::glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, static_cast<GLsizei>(sizeof(Vertex)),
                              reinterpret_cast<const void*>(offsetof(Vertex, x)));
    gl::glEnableVertexAttribArray(1);
    gl::glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, static_cast<GLsizei>(sizeof(Vertex)),
                              reinterpret_cast<const void*>(offsetof(Vertex, r)));
    gl::glBindVertexArray(0);
    gl::glBindBuffer(GL_ARRAY_BUFFER, 0);
}

void Renderer::render(const OrbitCamera& camera, int framebuffer_width, int framebuffer_height) {
    if (framebuffer_width <= 0 || framebuffer_height <= 0) return;

    gl::glViewport(0, 0, framebuffer_width, framebuffer_height);
    gl::glClearColor(0.016f, 0.020f, 0.032f, 1.0f);
    gl::glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    // 1. Gradient background (a fullscreen triangle generated from gl_VertexID).
    gl::glDisable(GL_DEPTH_TEST);
    gl::glDepthMask(GL_FALSE);
    gl::glDisable(GL_BLEND);
    gl::glUseProgram(background_program_);
    gl::glBindVertexArray(vao_);
    gl::glDrawArrays(GL_TRIANGLES, 0, 3);

    // 2. Translucent box faces, blended without depth writes.
    const Mat4 view_projection = camera.view_projection();
    std::array<GLfloat, 16> matrix{};
    for (std::size_t i = 0; i < matrix.size(); ++i) {
        matrix[i] = static_cast<GLfloat>(view_projection.values[i]);
    }
    gl::glEnable(GL_BLEND);
    gl::glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    gl::glUseProgram(color_program_);
    gl::glUniformMatrix4fv(color_view_proj_, 1, GL_FALSE, matrix.data());
    if (triangle_vertex_count_ > 0) {
        gl::glDrawArrays(GL_TRIANGLES, 0, static_cast<GLsizei>(triangle_vertex_count_));
    }

    // 3. Floor grid, box edges and axes with depth testing.
    gl::glEnable(GL_DEPTH_TEST);
    gl::glDepthFunc(GL_LEQUAL);
    gl::glDepthMask(GL_TRUE);
    if (line_vertex_count_ > 0) {
        gl::glDrawArrays(GL_LINES, static_cast<GLint>(triangle_vertex_count_),
                         static_cast<GLsizei>(line_vertex_count_));
    }

    gl::glDepthMask(GL_TRUE);
    gl::glBindVertexArray(0);
    gl::glUseProgram(0);
}

}  // namespace maxwell::viz
