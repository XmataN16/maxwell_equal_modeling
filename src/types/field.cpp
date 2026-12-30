#include "maxwell/types/field.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace maxwell {

namespace {

void require_same_shape(const GridShape& a, const GridShape& b, const char* what) {
    if (!(a == b)) throw std::invalid_argument(std::string(what) + ": shape mismatch");
}

}  // namespace

Real ScalarField3D::l2_norm() const {
    Real sum = 0.0;
    for (const Real value : data_) sum += value * value;
    return std::sqrt(sum);
}

ScalarField3D& ScalarField3D::operator+=(const ScalarField3D& other) {
    require_same_shape(shape_, other.shape_, "ScalarField3D::operator+=");
    for (std::size_t idx = 0; idx < data_.size(); ++idx) data_[idx] += other.data_[idx];
    return *this;
}

ScalarField3D& ScalarField3D::operator-=(const ScalarField3D& other) {
    require_same_shape(shape_, other.shape_, "ScalarField3D::operator-=");
    for (std::size_t idx = 0; idx < data_.size(); ++idx) data_[idx] -= other.data_[idx];
    return *this;
}

ScalarField3D& ScalarField3D::operator*=(Real scalar) {
    for (Real& value : data_) value *= scalar;
    return *this;
}

VectorField3D::VectorField3D(ScalarField3D x, ScalarField3D y, ScalarField3D z)
    : components_{std::move(x), std::move(y), std::move(z)} {
    const GridShape& shape = components_[0].shape();
    require_same_shape(shape, components_[1].shape(), "VectorField3D: component shapes differ");
    require_same_shape(shape, components_[2].shape(), "VectorField3D: component shapes differ");
}

VectorField3D& VectorField3D::operator+=(const VectorField3D& other) {
    for (std::size_t c = 0; c < 3; ++c) components_[c] += other.components_[c];
    return *this;
}

VectorField3D& VectorField3D::operator-=(const VectorField3D& other) {
    for (std::size_t c = 0; c < 3; ++c) components_[c] -= other.components_[c];
    return *this;
}

VectorField3D& VectorField3D::operator*=(Real scalar) {
    for (auto& component : components_) component *= scalar;
    return *this;
}

}  // namespace maxwell
