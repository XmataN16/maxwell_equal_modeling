#include "maxwell/viz/viewer.hpp"

#include <cstddef>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "maxwell/viz/gl.hpp"

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

#include "maxwell/config/config.hpp"
#include "maxwell/solver/solver_factory.hpp"
#include "maxwell/viz/camera.hpp"
#include "renderer.hpp"

namespace maxwell::viz {

namespace {

struct GlfwSession {
    GlfwSession() {
        if (glfwInit() != GLFW_TRUE) {
            throw std::runtime_error(
                "failed to initialize GLFW (is a graphical display available?)");
        }
    }
    ~GlfwSession() { glfwTerminate(); }

    GlfwSession(const GlfwSession&) = delete;
    GlfwSession& operator=(const GlfwSession&) = delete;
};

void glfw_error_callback(int code, const char* description) {
    std::cerr << "GLFW error " << code << ": "
              << (description != nullptr ? description : "unknown error") << '\n';
}

struct InputState {
    OrbitCamera camera;
    int active_button = -1;
    double last_x = 0.0;
    double last_y = 0.0;
};

InputState* input_state(GLFWwindow* window) {
    return static_cast<InputState*>(glfwGetWindowUserPointer(window));
}

void key_callback(GLFWwindow* window, int key, int /*scancode*/, int action, int mods) {
    if (key == GLFW_KEY_ESCAPE && action == GLFW_PRESS) {
        glfwSetWindowShouldClose(window, GLFW_TRUE);
        return;
    }
    constexpr int kModifiers = GLFW_MOD_CONTROL | GLFW_MOD_ALT | GLFW_MOD_SUPER;
    if ((key == GLFW_KEY_R || key == GLFW_KEY_HOME) && (action == GLFW_PRESS || action == GLFW_REPEAT) &&
        (mods & kModifiers) == 0) {
        if (InputState* state = input_state(window)) state->camera.reset();
    }
}

void mouse_button_callback(GLFWwindow* window, int button, int action, int /*mods*/) {
    if (button != GLFW_MOUSE_BUTTON_LEFT && button != GLFW_MOUSE_BUTTON_RIGHT &&
        button != GLFW_MOUSE_BUTTON_MIDDLE) {
        return;
    }
    InputState* state = input_state(window);
    if (state == nullptr) return;

    if (action == GLFW_PRESS && state->active_button == -1) {
        state->active_button = button;
        glfwGetCursorPos(window, &state->last_x, &state->last_y);
    } else if (action == GLFW_RELEASE && state->active_button == button) {
        state->active_button = -1;
    }
}

void cursor_position_callback(GLFWwindow* window, double x, double y) {
    InputState* state = input_state(window);
    if (state == nullptr) return;

    if (state->active_button != -1) {
        const double dx = x - state->last_x;
        const double dy = y - state->last_y;
        if (state->active_button == GLFW_MOUSE_BUTTON_LEFT) {
            state->camera.orbit(dx, dy);
        } else {
            // Cursor deltas are in window coordinates, so pan uses the window height too.
            int width = 0;
            int height = 0;
            glfwGetWindowSize(window, &width, &height);
            if (height > 0) {
                state->camera.pan(dx, dy, static_cast<Real>(height));
            }
        }
    }
    state->last_x = x;
    state->last_y = y;
}

void scroll_callback(GLFWwindow* window, double /*xoffset*/, double yoffset) {
    if (InputState* state = input_state(window)) state->camera.zoom(yoffset);
}

std::string gl_string(GLenum name) {
    const GLubyte* value = gl::glGetString(name);
    return value != nullptr ? reinterpret_cast<const char*>(value) : "unknown";
}

void save_screenshot(const std::filesystem::path& path, int width, int height) {
    if (width <= 0 || height <= 0) {
        throw std::runtime_error("cannot save screenshot: framebuffer is empty");
    }
    const std::size_t row_bytes = static_cast<std::size_t>(width) * 3;
    std::vector<unsigned char> pixels(row_bytes * static_cast<std::size_t>(height));
    gl::glPixelStorei(GL_PACK_ALIGNMENT, 1);
    gl::glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());

    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("cannot open screenshot file: " + path.string());
    }
    out << "P6\n" << width << ' ' << height << "\n255\n";
    for (int y = height - 1; y >= 0; --y) {
        const auto* row = reinterpret_cast<const char*>(
            pixels.data() + row_bytes * static_cast<std::size_t>(y));
        out.write(row, static_cast<std::streamsize>(row_bytes));
    }
    if (!out) {
        throw std::runtime_error("failed to write screenshot file: " + path.string());
    }
}

}  // namespace

void run_viewer(const std::filesystem::path& config_path, const ViewerOptions& options) {
    const ProblemConfig config = load_problem_config(config_path);
    const auto solver = SolverFactory::create(config);
    solver->initialize();

    glfwSetErrorCallback(&glfw_error_callback);
    GlfwSession glfw;

    glfwDefaultWindowHints();
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
#endif
    glfwWindowHint(GLFW_SAMPLES, 4);
    glfwWindowHint(GLFW_DEPTH_BITS, 24);

    using WindowPtr = std::unique_ptr<GLFWwindow, decltype(&glfwDestroyWindow)>;
    WindowPtr window(glfwCreateWindow(options.width, options.height, "Maxwell Viewer", nullptr, nullptr),
                     &glfwDestroyWindow);
    if (!window) {
        throw std::runtime_error(
            "failed to create an OpenGL 3.3 core window (check your graphics driver)");
    }
    glfwMakeContextCurrent(window.get());
    glfwSwapInterval(1);
    glfwSetWindowSizeLimits(window.get(), 480, 320, GLFW_DONT_CARE, GLFW_DONT_CARE);

    std::string gl_load_error;
    if (!gl::load(&gl_load_error)) throw std::runtime_error(gl_load_error);

    Renderer renderer(config.grid);

    InputState input;
    glfwSetWindowUserPointer(window.get(), &input);
    glfwSetKeyCallback(window.get(), &key_callback);
    glfwSetMouseButtonCallback(window.get(), &mouse_button_callback);
    glfwSetCursorPosCallback(window.get(), &cursor_position_callback);
    glfwSetScrollCallback(window.get(), &scroll_callback);

    const StructuredGrid3D& grid = config.grid;
    const std::string base_title =
        "Maxwell Viewer | " + std::string(to_string(config.solver)) + " | " +
        std::to_string(grid.nx()) + "x" + std::to_string(grid.ny()) + "x" +
        std::to_string(grid.nz());
    glfwSetWindowTitle(window.get(), base_title.c_str());

    std::cout << "viewer: " << solver->name() << ", grid " << grid.nx() << " x " << grid.ny()
              << " x " << grid.nz() << '\n';
    std::cout << "opengl: " << gl_string(GL_VERSION) << " (" << gl_string(GL_RENDERER) << ")\n";
    std::cout << "scene: empty domain box (field visualization is not implemented yet)\n";
    std::cout << "controls: LMB orbit, RMB/MMB pan, wheel zoom, R/Home reset view, Esc quit\n";

    std::size_t frames_rendered = 0;
    bool first_frame = true;
    int title_frames = 0;
    double title_timer = glfwGetTime();

    for (;;) {
        glfwPollEvents();
        const bool close_requested = glfwWindowShouldClose(window.get()) == GLFW_TRUE;

        int framebuffer_width = 0;
        int framebuffer_height = 0;
        glfwGetFramebufferSize(window.get(), &framebuffer_width, &framebuffer_height);
        if (framebuffer_width <= 0 || framebuffer_height <= 0) {
            if (close_requested) break;
            glfwWaitEvents();
            continue;
        }

        input.camera.aspect =
            static_cast<Real>(framebuffer_width) / static_cast<Real>(framebuffer_height);
        renderer.render(input.camera, framebuffer_width, framebuffer_height);
        if (first_frame) {
            first_frame = false;
            const GLenum error = gl::glGetError();
            if (error != GL_NO_ERROR) {
                std::cerr << "warning: OpenGL error 0x" << std::hex << error << std::dec
                          << " after the first frame\n";
            }
        }

        ++frames_rendered;
        const bool last_frame =
            close_requested ||
            (options.max_frames > 0 && frames_rendered >= options.max_frames);
        if (last_frame && !options.screenshot.empty()) {
            save_screenshot(options.screenshot, framebuffer_width, framebuffer_height);
        }
        glfwSwapBuffers(window.get());
        if (last_frame) break;

        ++title_frames;
        const double now = glfwGetTime();
        if (now - title_timer >= 0.5) {
            const double fps = static_cast<double>(title_frames) / (now - title_timer);
            const std::string title =
                base_title + " | " + std::to_string(static_cast<long long>(fps + 0.5)) + " fps";
            glfwSetWindowTitle(window.get(), title.c_str());
            title_timer = now;
            title_frames = 0;
        }
    }
}

}  // namespace maxwell::viz
