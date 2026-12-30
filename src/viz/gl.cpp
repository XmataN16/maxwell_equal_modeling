#include "maxwell/viz/gl.hpp"

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

namespace maxwell::gl {

bool load(std::string* error) {
    std::string missing;
#define MAXWELL_GL_LOAD(type, name)                                                       \
    name = reinterpret_cast<type>(glfwGetProcAddress(#name));                             \
    if (name == nullptr) {                                                                \
        if (!missing.empty()) missing += ", ";                                            \
        missing += #name;                                                                 \
    }
    MAXWELL_GL_FUNCTIONS(MAXWELL_GL_LOAD)
#undef MAXWELL_GL_LOAD

    if (!missing.empty()) {
        if (error != nullptr) *error = "missing OpenGL functions: " + missing;
        return false;
    }
    return true;
}

}  // namespace maxwell::gl
