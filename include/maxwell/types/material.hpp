#pragma once

#include "maxwell/types/field.hpp"
#include "maxwell/types/grid_types.hpp"

namespace maxwell {

// Isotropic linear medium sampled at grid nodes.
//   epsilon_r -- relative permittivity (> 0)
//   mu_r      -- relative permeability (> 0)
//   sigma     -- electric conductivity, S/m (>= 0)
struct Medium {
    ScalarField3D epsilon_r;
    ScalarField3D mu_r;
    ScalarField3D sigma;

    Medium() = default;

    explicit Medium(const GridShape& shape, Real eps_r = 1.0, Real mu_r_ = 1.0, Real sigma_ = 0.0)
        : epsilon_r(shape, eps_r), mu_r(shape, mu_r_), sigma(shape, sigma_) {}

    [[nodiscard]] static Medium uniform(const GridShape& shape, Real eps_r = 1.0, Real mu_r_ = 1.0,
                                        Real sigma_ = 0.0) {
        return Medium(shape, eps_r, mu_r_, sigma_);
    }

    // Checks shapes, epsilon_r > 0, mu_r > 0, sigma >= 0 and finiteness of all values.
    void validate(const GridShape& expected) const;

    // n = sqrt(epsilon_r * mu_r).
    [[nodiscard]] ScalarField3D refractive_index() const;

    // Phase speed v = c0 / n.
    [[nodiscard]] ScalarField3D wave_speed() const;
};

}  // namespace maxwell
