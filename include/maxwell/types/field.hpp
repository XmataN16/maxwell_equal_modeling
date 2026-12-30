#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "maxwell/types/basic.hpp"
#include "maxwell/types/grid_types.hpp"

namespace maxwell {

// Contiguous node-centered scalar field on a 3D grid.
// Flat index: flat = i + nx * (j + ny * k)  (i is the fastest index).
class ScalarField3D {
public:
    using value_type = Real;

    ScalarField3D() = default;

    explicit ScalarField3D(const GridShape& shape, Real value = 0.0) {
        resize(shape, value);
    }

    void resize(const GridShape& shape, Real value = 0.0) {
        shape_ = shape;
        data_.assign(shape.size(), value);
    }

    void fill(Real value) { std::fill(data_.begin(), data_.end(), value); }

    [[nodiscard]] const GridShape& shape() const noexcept { return shape_; }
    [[nodiscard]] std::size_t nx() const noexcept { return shape_.nx; }
    [[nodiscard]] std::size_t ny() const noexcept { return shape_.ny; }
    [[nodiscard]] std::size_t nz() const noexcept { return shape_.nz; }
    [[nodiscard]] std::size_t size() const noexcept { return data_.size(); }
    [[nodiscard]] bool empty() const noexcept { return data_.empty(); }

    [[nodiscard]] std::size_t index(std::size_t i, std::size_t j, std::size_t k) const noexcept {
        return i + shape_.nx * (j + shape_.ny * k);
    }

    [[nodiscard]] bool contains(std::size_t i, std::size_t j, std::size_t k) const noexcept {
        return i < shape_.nx && j < shape_.ny && k < shape_.nz;
    }

    Real& operator()(std::size_t i, std::size_t j, std::size_t k) { return data_[index(i, j, k)]; }
    const Real& operator()(std::size_t i, std::size_t j, std::size_t k) const {
        return data_[index(i, j, k)];
    }

    // Bounds-checked access.
    Real& at(std::size_t i, std::size_t j, std::size_t k) {
        if (!contains(i, j, k)) throw std::out_of_range("ScalarField3D::at: index out of range");
        return (*this)(i, j, k);
    }

    const Real& at(std::size_t i, std::size_t j, std::size_t k) const {
        if (!contains(i, j, k)) throw std::out_of_range("ScalarField3D::at: index out of range");
        return (*this)(i, j, k);
    }

    Real& operator[](std::size_t flat) { return data_[flat]; }
    const Real& operator[](std::size_t flat) const { return data_[flat]; }

    [[nodiscard]] Real* data() noexcept { return data_.data(); }
    [[nodiscard]] const Real* data() const noexcept { return data_.data(); }

    [[nodiscard]] Real min() const {
        if (empty()) throw std::logic_error("ScalarField3D::min: field is empty");
        return *std::min_element(data_.begin(), data_.end());
    }

    [[nodiscard]] Real max() const {
        if (empty()) throw std::logic_error("ScalarField3D::max: field is empty");
        return *std::max_element(data_.begin(), data_.end());
    }

    // sqrt(sum(f^2)) over all nodes.
    [[nodiscard]] Real l2_norm() const;

    ScalarField3D& operator+=(const ScalarField3D& other);
    ScalarField3D& operator-=(const ScalarField3D& other);
    ScalarField3D& operator*=(Real scalar);

private:
    GridShape shape_{};
    std::vector<Real> data_;
};

[[nodiscard]] inline ScalarField3D operator+(ScalarField3D a, const ScalarField3D& b) {
    return a += b;
}
[[nodiscard]] inline ScalarField3D operator-(ScalarField3D a, const ScalarField3D& b) {
    return a -= b;
}
[[nodiscard]] inline ScalarField3D operator*(ScalarField3D a, Real s) { return a *= s; }
[[nodiscard]] inline ScalarField3D operator*(Real s, ScalarField3D a) { return a *= s; }

// Three-component vector field (components share one shape).
class VectorField3D {
public:
    VectorField3D() = default;

    explicit VectorField3D(const GridShape& shape, Real value = 0.0)
        : components_{ScalarField3D(shape, value), ScalarField3D(shape, value),
                       ScalarField3D(shape, value)} {}

    explicit VectorField3D(ScalarField3D x, ScalarField3D y, ScalarField3D z);

    void resize(const GridShape& shape, Real value = 0.0) {
        for (auto& component : components_) component.resize(shape, value);
    }

    void fill(Real value) {
        for (auto& component : components_) component.fill(value);
    }

    [[nodiscard]] const GridShape& shape() const noexcept { return components_[0].shape(); }
    [[nodiscard]] std::size_t size() const noexcept { return components_[0].size(); }
    [[nodiscard]] bool empty() const noexcept { return components_[0].empty(); }

    [[nodiscard]] ScalarField3D& component(std::size_t c) { return components_.at(c); }
    [[nodiscard]] const ScalarField3D& component(std::size_t c) const { return components_.at(c); }

    [[nodiscard]] ScalarField3D& x() noexcept { return components_[0]; }
    [[nodiscard]] ScalarField3D& y() noexcept { return components_[1]; }
    [[nodiscard]] ScalarField3D& z() noexcept { return components_[2]; }
    [[nodiscard]] const ScalarField3D& x() const noexcept { return components_[0]; }
    [[nodiscard]] const ScalarField3D& y() const noexcept { return components_[1]; }
    [[nodiscard]] const ScalarField3D& z() const noexcept { return components_[2]; }

    [[nodiscard]] Vec3 operator()(std::size_t i, std::size_t j, std::size_t k) const {
        return {components_[0](i, j, k), components_[1](i, j, k), components_[2](i, j, k)};
    }

    void set(std::size_t i, std::size_t j, std::size_t k, const Vec3& value) {
        components_[0](i, j, k) = value.x;
        components_[1](i, j, k) = value.y;
        components_[2](i, j, k) = value.z;
    }

    VectorField3D& operator+=(const VectorField3D& other);
    VectorField3D& operator-=(const VectorField3D& other);
    VectorField3D& operator*=(Real scalar);

private:
    std::array<ScalarField3D, 3> components_{};
};

[[nodiscard]] inline VectorField3D operator+(VectorField3D a, const VectorField3D& b) {
    return a += b;
}
[[nodiscard]] inline VectorField3D operator-(VectorField3D a, const VectorField3D& b) {
    return a -= b;
}
[[nodiscard]] inline VectorField3D operator*(VectorField3D a, Real s) { return a *= s; }
[[nodiscard]] inline VectorField3D operator*(Real s, VectorField3D a) { return a *= s; }

}  // namespace maxwell
