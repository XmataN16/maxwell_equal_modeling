#pragma once

#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/types/basic.hpp"
#include "maxwell/types/boundary.hpp"
#include "maxwell/types/material.hpp"

namespace maxwell {

enum class SolverKind {
    Maxwell,
    Wave,
    Eikonal,
};

[[nodiscard]] constexpr std::string_view to_string(SolverKind kind) {
    switch (kind) {
        case SolverKind::Maxwell: return "maxwell";
        case SolverKind::Wave: return "wave";
        case SolverKind::Eikonal: return "eikonal";
    }
    return "unknown";
}

[[nodiscard]] inline SolverKind solver_kind_from_string(std::string_view text) {
    if (text == "maxwell") return SolverKind::Maxwell;
    if (text == "wave") return SolverKind::Wave;
    if (text == "eikonal") return SolverKind::Eikonal;
    throw std::invalid_argument("unknown solver type: " + std::string(text));
}

// Analytic or file-based recipe for an initial field profile.
// Scalar fields use amplitude.x; vector fields use all three components.
//   Zero       : 0
//   Constant   : amplitude
//   Gaussian   : amplitude * exp(-0.5 * sum(((r - center)_a / width_a)^2))
//   PlaneWave  : amplitude * cos(dot(wave_vector, r) + phase)
//   PointSource: T = 0 at the node nearest to center, +infinity elsewhere (eikonal)
//   FromFile   : scalar/vector field loaded from a binary .mxwf file
enum class InitialProfile {
    Zero,
    Constant,
    Gaussian,
    PlaneWave,
    PointSource,
    FromFile,
};

[[nodiscard]] constexpr std::string_view to_string(InitialProfile profile) {
    switch (profile) {
        case InitialProfile::Zero: return "zero";
        case InitialProfile::Constant: return "constant";
        case InitialProfile::Gaussian: return "gaussian";
        case InitialProfile::PlaneWave: return "plane_wave";
        case InitialProfile::PointSource: return "point_source";
        case InitialProfile::FromFile: return "from_file";
    }
    return "unknown";
}

[[nodiscard]] inline InitialProfile initial_profile_from_string(std::string_view text) {
    if (text == "zero") return InitialProfile::Zero;
    if (text == "constant") return InitialProfile::Constant;
    if (text == "gaussian") return InitialProfile::Gaussian;
    if (text == "plane_wave") return InitialProfile::PlaneWave;
    if (text == "point_source") return InitialProfile::PointSource;
    if (text == "from_file") return InitialProfile::FromFile;
    throw std::invalid_argument("unknown initial profile: " + std::string(text));
}

struct FieldInitializer {
    InitialProfile type = InitialProfile::Zero;
    Vec3 amplitude{};
    Vec3 center{};
    Vec3 width{1.0, 1.0, 1.0};
    Vec3 wave_vector{};
    Real phase = 0.0;
    std::filesystem::path file;

    [[nodiscard]] static FieldInitializer zero() { return {}; }

    [[nodiscard]] static FieldInitializer constant(const Vec3& amplitude) {
        FieldInitializer init;
        init.type = InitialProfile::Constant;
        init.amplitude = amplitude;
        return init;
    }

    [[nodiscard]] static FieldInitializer gaussian(const Vec3& amplitude, const Vec3& center,
                                                   const Vec3& width) {
        FieldInitializer init;
        init.type = InitialProfile::Gaussian;
        init.amplitude = amplitude;
        init.center = center;
        init.width = width;
        return init;
    }

    [[nodiscard]] static FieldInitializer plane_wave(const Vec3& amplitude, const Vec3& wave_vector,
                                                     Real phase = 0.0) {
        FieldInitializer init;
        init.type = InitialProfile::PlaneWave;
        init.amplitude = amplitude;
        init.wave_vector = wave_vector;
        init.phase = phase;
        return init;
    }

    [[nodiscard]] static FieldInitializer point_source(const Vec3& position) {
        FieldInitializer init;
        init.type = InitialProfile::PointSource;
        init.center = position;
        return init;
    }

    [[nodiscard]] static FieldInitializer from_file(std::filesystem::path path) {
        FieldInitializer init;
        init.type = InitialProfile::FromFile;
        init.file = std::move(path);
        return init;
    }
};

struct WaveConfig {
    FieldInitializer u;      // u(r, 0)
    FieldInitializer u_dot;  // du/dt(r, 0)
    Real dt = 0.0;           // time step; 0 selects the CFL-limited value automatically
    std::size_t steps = 1;
};

struct MaxwellConfig {
    FieldInitializer e;  // E(r, 0)
    FieldInitializer h;  // H(r, 0)
    Real dt = 0.0;       // time step; 0 selects the CFL-limited value automatically
    std::size_t steps = 1;
};

struct EikonalConfig {
    FieldInitializer initial_t = FieldInitializer::point_source({0.0, 0.0, 0.0});
    Real tolerance = 1e-6;              // stop when max |delta T| per sweep < tolerance
    std::size_t max_iterations = 1000;  // each iteration = 8 directional sweeps
};

struct ProblemConfig {
    SolverKind solver = SolverKind::Wave;
    StructuredGrid3D grid;
    Medium medium;
    BoundarySet boundaries;
    WaveConfig wave;
    MaxwellConfig maxwell;
    EikonalConfig eikonal;
};

}  // namespace maxwell
