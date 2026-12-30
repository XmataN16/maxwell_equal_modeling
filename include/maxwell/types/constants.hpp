#pragma once

#include <numbers>

#include "maxwell/types/basic.hpp"

namespace maxwell::constants {

inline constexpr Real pi = std::numbers::pi_v<Real>;

// CODATA 2022 values (SI).
inline constexpr Real epsilon0 = 8.8541878188e-12;  // electric constant, F/m
inline constexpr Real mu0 = 1.25663706127e-6;       // magnetic constant, N/A^2
inline constexpr Real c0 = 299792458.0;             // speed of light in vacuum, m/s (exact)

// Vacuum impedance Z0 = mu0 * c0 ~= 376.730313412 Ohm.
inline constexpr Real z0 = mu0 * c0;

}  // namespace maxwell::constants
