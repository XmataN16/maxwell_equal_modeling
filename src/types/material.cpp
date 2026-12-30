#include "maxwell/types/material.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "maxwell/types/constants.hpp"

namespace maxwell {

namespace {

void validate_scalar_field(const ScalarField3D& field, const GridShape& expected, const char* name) {
    if (!(field.shape() == expected)) {
        throw std::invalid_argument(std::string("Medium::validate: shape of ") + name +
                                    " does not match the grid");
    }
    for (std::size_t idx = 0; idx < field.size(); ++idx) {
        if (!std::isfinite(field[idx])) {
            throw std::invalid_argument(std::string("Medium::validate: non-finite value in ") + name);
        }
    }
}

}  // namespace

void Medium::validate(const GridShape& expected) const {
    validate_scalar_field(epsilon_r, expected, "epsilon_r");
    validate_scalar_field(mu_r, expected, "mu_r");
    validate_scalar_field(sigma, expected, "sigma");

    for (std::size_t idx = 0; idx < epsilon_r.size(); ++idx) {
        if (!(epsilon_r[idx] > 0.0)) {
            throw std::invalid_argument("Medium::validate: epsilon_r must be > 0");
        }
        if (!(mu_r[idx] > 0.0)) {
            throw std::invalid_argument("Medium::validate: mu_r must be > 0");
        }
        if (sigma[idx] < 0.0) {
            throw std::invalid_argument("Medium::validate: sigma must be >= 0");
        }
    }
}

ScalarField3D Medium::refractive_index() const {
    ScalarField3D result(epsilon_r.shape());
    for (std::size_t idx = 0; idx < result.size(); ++idx) {
        result[idx] = std::sqrt(epsilon_r[idx] * mu_r[idx]);
    }
    return result;
}

ScalarField3D Medium::wave_speed() const {
    ScalarField3D result = refractive_index();
    const Real c0 = constants::c0;
    for (std::size_t idx = 0; idx < result.size(); ++idx) result[idx] = c0 / result[idx];
    return result;
}

}  // namespace maxwell
