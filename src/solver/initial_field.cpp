#include "maxwell/solver/initial_field.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

#include "maxwell/io/binary_io.hpp"

namespace maxwell {

namespace {

void validate_width(const Vec3& width) {
    if (!(width.x > 0.0) || !(width.y > 0.0) || !(width.z > 0.0)) {
        throw std::invalid_argument("initial field: Gaussian width must be > 0 on every axis");
    }
}

[[nodiscard]] Real gaussian_at(const Vec3& position, const Vec3& center, const Vec3& width) {
    const Real dx = (position.x - center.x) / width.x;
    const Real dy = (position.y - center.y) / width.y;
    const Real dz = (position.z - center.z) / width.z;
    return std::exp(-0.5 * (dx * dx + dy * dy + dz * dz));
}

[[nodiscard]] bool same_shape(const ScalarField3D& field, const StructuredGrid3D& grid) {
    return field.shape() == grid.shape();
}

}  // namespace

ScalarField3D make_scalar_field(const FieldInitializer& init, const StructuredGrid3D& grid) {
    const GridShape& shape = grid.shape();

    switch (init.type) {
        case InitialProfile::Zero:
            return ScalarField3D(shape, 0.0);

        case InitialProfile::Constant:
            return ScalarField3D(shape, init.amplitude.x);

        case InitialProfile::Gaussian: {
            validate_width(init.width);
            ScalarField3D field(shape);
            for (std::size_t k = 0; k < grid.nz(); ++k) {
                for (std::size_t j = 0; j < grid.ny(); ++j) {
                    for (std::size_t i = 0; i < grid.nx(); ++i) {
                        field(i, j, k) =
                            init.amplitude.x * gaussian_at(grid.coordinate(i, j, k), init.center, init.width);
                    }
                }
            }
            return field;
        }

        case InitialProfile::PlaneWave: {
            ScalarField3D field(shape);
            for (std::size_t k = 0; k < grid.nz(); ++k) {
                for (std::size_t j = 0; j < grid.ny(); ++j) {
                    for (std::size_t i = 0; i < grid.nx(); ++i) {
                        const Real phase = dot(init.wave_vector, grid.coordinate(i, j, k)) + init.phase;
                        field(i, j, k) = init.amplitude.x * std::cos(phase);
                    }
                }
            }
            return field;
        }

        case InitialProfile::PointSource: {
            if (!std::isfinite(init.center.x) || !std::isfinite(init.center.y) ||
                !std::isfinite(init.center.z)) {
                throw std::invalid_argument("initial field: point source position must be finite");
            }
            const Real inf = std::numeric_limits<Real>::infinity();
            ScalarField3D field(shape, inf);
            const auto nearest = [&](Real coordinate, Real origin, Real step, std::size_t n) {
                const auto index = static_cast<std::ptrdiff_t>(std::llround((coordinate - origin) / step));
                if (index < 0) return std::size_t{0};
                if (index >= static_cast<std::ptrdiff_t>(n)) return n - 1;
                return static_cast<std::size_t>(index);
            };
            const std::size_t i = nearest(init.center.x, grid.origin().x, grid.dx(), grid.nx());
            const std::size_t j = nearest(init.center.y, grid.origin().y, grid.dy(), grid.ny());
            const std::size_t k = nearest(init.center.z, grid.origin().z, grid.dz(), grid.nz());
            field(i, j, k) = 0.0;
            return field;
        }

        case InitialProfile::FromFile: {
            ScalarField3D field = io::load_scalar_field(init.file);
            if (!same_shape(field, grid)) {
                throw std::invalid_argument("initial field: binary field '" + init.file.string() +
                                            "' shape does not match the grid");
            }
            return field;
        }
    }
    throw std::logic_error("make_scalar_field: unknown initial profile");
}

VectorField3D make_vector_field(const FieldInitializer& init, const StructuredGrid3D& grid) {
    const GridShape& shape = grid.shape();

    switch (init.type) {
        case InitialProfile::Zero:
            return VectorField3D(shape, 0.0);

        case InitialProfile::Constant:
            return VectorField3D(ScalarField3D(shape, init.amplitude.x),
                                 ScalarField3D(shape, init.amplitude.y),
                                 ScalarField3D(shape, init.amplitude.z));

        case InitialProfile::Gaussian: {
            validate_width(init.width);
            VectorField3D field(shape);
            for (std::size_t k = 0; k < grid.nz(); ++k) {
                for (std::size_t j = 0; j < grid.ny(); ++j) {
                    for (std::size_t i = 0; i < grid.nx(); ++i) {
                        const Real g = gaussian_at(grid.coordinate(i, j, k), init.center, init.width);
                        field.set(i, j, k, init.amplitude * g);
                    }
                }
            }
            return field;
        }

        case InitialProfile::PlaneWave: {
            VectorField3D field(shape);
            for (std::size_t k = 0; k < grid.nz(); ++k) {
                for (std::size_t j = 0; j < grid.ny(); ++j) {
                    for (std::size_t i = 0; i < grid.nx(); ++i) {
                        const Real phase = dot(init.wave_vector, grid.coordinate(i, j, k)) + init.phase;
                        field.set(i, j, k, init.amplitude * std::cos(phase));
                    }
                }
            }
            return field;
        }

        case InitialProfile::PointSource:
            throw std::invalid_argument("initial field: PointSource is only valid for scalar fields");

        case InitialProfile::FromFile: {
            VectorField3D field = io::load_vector_field(init.file);
            if (!(field.shape() == shape)) {
                throw std::invalid_argument("initial field: binary field '" + init.file.string() +
                                            "' shape does not match the grid");
            }
            return field;
        }
    }
    throw std::logic_error("make_vector_field: unknown initial profile");
}

}  // namespace maxwell
