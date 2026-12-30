#pragma once

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#endif

#include <GL/glcorearb.h>

#include <string>

// Minimal OpenGL 3.3 core loader. All functions are resolved at runtime through GLFW,
// so no GLAD/GLEW dependency is needed and the same code works on WSL and Windows.
namespace maxwell::gl {

#define MAXWELL_GL_FUNCTIONS(X)                       \
    X(PFNGLGETERRORPROC, glGetError)                  \
    X(PFNGLGETSTRINGPROC, glGetString)                \
    X(PFNGLVIEWPORTPROC, glViewport)                  \
    X(PFNGLCLEARCOLORPROC, glClearColor)              \
    X(PFNGLCLEARPROC, glClear)                        \
    X(PFNGLENABLEPROC, glEnable)                      \
    X(PFNGLDISABLEPROC, glDisable)                    \
    X(PFNGLBLENDFUNCPROC, glBlendFunc)                \
    X(PFNGLDEPTHFUNCPROC, glDepthFunc)                \
    X(PFNGLDEPTHMASKPROC, glDepthMask)                \
    X(PFNGLDRAWARRAYSPROC, glDrawArrays)              \
    X(PFNGLREADPIXELSPROC, glReadPixels)              \
    X(PFNGLPIXELSTOREIPROC, glPixelStorei)            \
    X(PFNGLGENVERTEXARRAYSPROC, glGenVertexArrays)    \
    X(PFNGLBINDVERTEXARRAYPROC, glBindVertexArray)    \
    X(PFNGLDELETEVERTEXARRAYSPROC, glDeleteVertexArrays) \
    X(PFNGLGENBUFFERSPROC, glGenBuffers)              \
    X(PFNGLBINDBUFFERPROC, glBindBuffer)              \
    X(PFNGLBUFFERDATAPROC, glBufferData)              \
    X(PFNGLDELETEBUFFERSPROC, glDeleteBuffers)        \
    X(PFNGLENABLEVERTEXATTRIBARRAYPROC, glEnableVertexAttribArray) \
    X(PFNGLVERTEXATTRIBPOINTERPROC, glVertexAttribPointer) \
    X(PFNGLCREATESHADERPROC, glCreateShader)          \
    X(PFNGLSHADERSOURCEPROC, glShaderSource)          \
    X(PFNGLCOMPILESHADERPROC, glCompileShader)        \
    X(PFNGLGETSHADERIVPROC, glGetShaderiv)            \
    X(PFNGLGETSHADERINFOLOGPROC, glGetShaderInfoLog)  \
    X(PFNGLDELETESHADERPROC, glDeleteShader)          \
    X(PFNGLCREATEPROGRAMPROC, glCreateProgram)        \
    X(PFNGLATTACHSHADERPROC, glAttachShader)          \
    X(PFNGLLINKPROGRAMPROC, glLinkProgram)            \
    X(PFNGLGETPROGRAMIVPROC, glGetProgramiv)          \
    X(PFNGLGETPROGRAMINFOLOGPROC, glGetProgramInfoLog) \
    X(PFNGLUSEPROGRAMPROC, glUseProgram)              \
    X(PFNGLDELETEPROGRAMPROC, glDeleteProgram)        \
    X(PFNGLGETUNIFORMLOCATIONPROC, glGetUniformLocation) \
    X(PFNGLUNIFORMMATRIX4FVPROC, glUniformMatrix4fv)

#define MAXWELL_GL_DECLARE(type, name) inline type name = nullptr;
MAXWELL_GL_FUNCTIONS(MAXWELL_GL_DECLARE)
#undef MAXWELL_GL_DECLARE

// Resolves all required entry points for the current context.
// Returns false and fills *error (if non-null) when any function is missing.
[[nodiscard]] bool load(std::string* error = nullptr);

}  // namespace maxwell::gl
