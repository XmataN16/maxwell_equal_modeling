#include <cmath>
#include <stdexcept>

#include "maxwell/grid/structured_grid.hpp"
#include "maxwell/types/basic.hpp"
#include "maxwell/types/boundary.hpp"
#include "maxwell/types/constants.hpp"
#include "maxwell/types/field.hpp"
#include "maxwell/types/material.hpp"
#include "test_framework.hpp"

using namespace maxwell;

TEST_CASE(vec3_operations) {
    const Vec3 a{1.0, 2.0, 3.0};
    const Vec3 b{4.0, -5.0, 6.0};

    CHECK_NEAR(dot(a, b), 4.0 - 10.0 + 18.0, 1e-12);
    CHECK_NEAR(norm(Vec3{3.0, 4.0, 0.0}), 5.0, 1e-12);
    CHECK_NEAR(norm2(a), 14.0, 1e-12);

    const Vec3 c = cross(Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0});
    CHECK_NEAR(c.x, 0.0, 0.0);
    CHECK_NEAR(c.y, 0.0, 0.0);
    CHECK_NEAR(c.z, 1.0, 0.0);

    const Vec3 d = (a + b) * 2.0 - b / 2.0;
    CHECK_NEAR(d.x, 8.0, 1e-12);
    CHECK_NEAR(d.y, -3.5, 1e-12);
    CHECK_NEAR(d.z, 15.0, 1e-12);

    Vec3 e{1.0, 1.0, 1.0};
    e[1] = 5.0;
    CHECK_NEAR(e[1], 5.0, 0.0);
    CHECK_NEAR(e.z, 1.0, 0.0);
}

TEST_CASE(physical_constants) {
    CHECK_NEAR(constants::c0, 299792458.0, 0.0);
    CHECK_NEAR(constants::epsilon0, 8.8541878188e-12, 1e-24);
    CHECK_NEAR(1.0 / std::sqrt(constants::epsilon0 * constants::mu0), constants::c0, 0.1);
    CHECK_NEAR(constants::z0, 376.730313412, 1e-6);
}

TEST_CASE(grid_from_bounds_and_indexing) {
    const GridShape shape{5, 3, 2};
    CHECK_EQ(shape.size(), std::size_t{30});
    CHECK(!shape.empty());

    const Box3D box{{0.0, 0.0, 0.0}, {4.0, 2.0, 1.0}};
    const StructuredGrid3D grid = StructuredGrid3D::from_bounds(shape, box);
    CHECK_NEAR(grid.dx(), 1.0, 0.0);
    CHECK_NEAR(grid.dy(), 1.0, 0.0);
    CHECK_NEAR(grid.dz(), 1.0, 0.0);
    CHECK_EQ(grid.size(), std::size_t{30});
    CHECK_NEAR(grid.extent().x, 4.0, 0.0);
    CHECK_NEAR(grid.bounds().max.z, 1.0, 0.0);
    CHECK_NEAR(grid.coordinate(2, 1, 1).x, 2.0, 0.0);
    CHECK_NEAR(grid.coordinate(2, 1, 1).y, 1.0, 0.0);
    CHECK_NEAR(grid.coordinate(2, 1, 1).z, 1.0, 0.0);
    CHECK_EQ(grid.index(4, 2, 1), std::size_t{29});
    CHECK_EQ(grid.index(1, 2, 1), grid.index(0, 2, 1) + 1);
    CHECK(grid.contains(4, 2, 1));
    CHECK(!grid.contains(5, 0, 0));
    CHECK_NEAR(grid.cell_volume(), 1.0, 0.0);
}

TEST_CASE(grid_without_endpoints_is_cell_type) {
    const GridShape shape{4, 3, 2};
    const Box3D box{{0.0, 0.0, 0.0}, {4.0, 2.0, 1.0}};
    const StructuredGrid3D grid = StructuredGrid3D::from_bounds(shape, box, false);
    CHECK_NEAR(grid.dx(), 1.0, 0.0);
    CHECK_NEAR(grid.dy(), 2.0 / 3.0, 1e-12);
    CHECK_NEAR(grid.dz(), 0.5, 0.0);
    CHECK_NEAR(grid.bounds().max.x, 3.0, 0.0);
    CHECK_NEAR(grid.bounds().max.y, 4.0 / 3.0, 1e-12);
    CHECK_NEAR(grid.bounds().max.z, 0.5, 0.0);
}

TEST_CASE(grid_validation) {
    CHECK_THROWS_AS(StructuredGrid3D(GridShape{0, 4, 4}, GridSpacing{1.0, 1.0, 1.0}),
                    std::invalid_argument);
    CHECK_THROWS_AS(StructuredGrid3D(GridShape{4, 4, 4}, GridSpacing{0.0, 1.0, 1.0}),
                    std::invalid_argument);
    CHECK_THROWS_AS(StructuredGrid3D(GridShape{4, 4, 4}, GridSpacing{1.0, -1.0, 1.0}),
                    std::invalid_argument);
    const StructuredGrid3D default_grid;
    CHECK(default_grid.empty());
    CHECK_THROWS_AS(default_grid.validate(), std::invalid_argument);

    CHECK_THROWS_AS(StructuredGrid3D::from_bounds(GridShape{1, 4, 4}, Box3D{{0, 0, 0}, {1, 1, 1}}),
                    std::invalid_argument);

    CHECK_EQ(wrap_index(-1, 5), std::size_t{4});
    CHECK_EQ(wrap_index(5, 5), std::size_t{0});
    CHECK_EQ(wrap_index(-6, 5), std::size_t{4});
    CHECK_EQ(wrap_index(3, 5), std::size_t{3});
}

TEST_CASE(scalar_field_basics) {
    const ScalarField3D empty;
    CHECK(empty.empty());
    CHECK_THROWS_AS(empty.min(), std::logic_error);

    ScalarField3D field(GridShape{2, 2, 2});
    CHECK_EQ(field.size(), std::size_t{8});
    CHECK_NEAR(field(1, 0, 1), 0.0, 0.0);
    CHECK_EQ(field.index(1, 0, 1), std::size_t{5});

    for (std::size_t flat = 0; flat < field.size(); ++flat) field[flat] = static_cast<Real>(flat);
    CHECK_NEAR(field(1, 0, 1), 5.0, 0.0);
    CHECK_NEAR(field.min(), 0.0, 0.0);
    CHECK_NEAR(field.max(), 7.0, 0.0);
    CHECK_THROWS_AS(field.at(2, 0, 0), std::out_of_range);

    ScalarField3D other(GridShape{2, 2, 2}, 1.0);
    field += other;
    CHECK_NEAR(field[0], 1.0, 0.0);
    CHECK_NEAR(field[7], 8.0, 0.0);
    field -= other;
    field *= 2.0;
    CHECK_NEAR(field[0], 0.0, 0.0);
    CHECK_NEAR(field[7], 14.0, 0.0);

    ScalarField3D different(GridShape{3, 2, 2});
    CHECK_THROWS_AS(field += different, std::invalid_argument);
    CHECK_THROWS_AS(field - different, std::invalid_argument);

    ScalarField3D norm_field(GridShape{2, 1, 1});
    norm_field[0] = 3.0;
    norm_field[1] = 4.0;
    CHECK_NEAR(norm_field.l2_norm(), 5.0, 1e-12);
}

TEST_CASE(vector_and_material_fields) {
    const GridShape shape{3, 3, 3};
    VectorField3D v(shape);
    v.set(1, 1, 1, Vec3{1.0, 2.0, 3.0});
    const Vec3 value = v(1, 1, 1);
    CHECK_NEAR(value.x, 1.0, 0.0);
    CHECK_NEAR(value.y, 2.0, 0.0);
    CHECK_NEAR(value.z, 3.0, 0.0);
    CHECK_NEAR(v.component(2)(1, 1, 1), 3.0, 0.0);
}

TEST_CASE(vector_field_shape_mismatch_throws) {
    CHECK_THROWS_AS(VectorField3D(ScalarField3D(GridShape{2, 2, 2}), ScalarField3D(GridShape{2, 2, 2}),
                                  ScalarField3D(GridShape{2, 2, 3})),
                    std::invalid_argument);
}

TEST_CASE(medium_derived_quantities) {
    const GridShape shape{2, 2, 2};
    const Medium medium = Medium::uniform(shape, 4.0, 1.0, 0.0);
    const ScalarField3D n = medium.refractive_index();
    const ScalarField3D c = medium.wave_speed();
    CHECK_NEAR(n[0], 2.0, 1e-12);
    CHECK_NEAR(c[0], constants::c0 / 2.0, 1e-3);

    medium.validate(shape);

    Medium invalid_eps = Medium::uniform(shape, 0.0);
    CHECK_THROWS_AS(invalid_eps.validate(shape), std::invalid_argument);
    Medium invalid_sigma = Medium::uniform(shape, 1.0, 1.0, -1.0);
    CHECK_THROWS_AS(invalid_sigma.validate(shape), std::invalid_argument);
    Medium inconsistent = Medium::uniform(shape);
    inconsistent.epsilon_r = ScalarField3D(GridShape{2, 2, 3});
    CHECK_THROWS_AS(inconsistent.validate(shape), std::invalid_argument);
}

TEST_CASE(boundary_set_validation) {
    const BoundarySet defaults;
    CHECK(defaults[Face::XMin].type == BoundaryType::Dirichlet);
    CHECK(!defaults.fully_periodic());

    const BoundarySet periodic = BoundarySet::periodic();
    CHECK(periodic.fully_periodic());
    periodic.validate();

    BoundarySet mixed = BoundarySet::periodic();
    CHECK(mixed.periodic_axis(0));
    mixed[Face::XMax] = {BoundaryType::Dirichlet, 0.0};
    CHECK_THROWS_AS(mixed.validate(), std::invalid_argument);

    BoundarySet per_axis = BoundarySet::periodic();
    per_axis[Face::YMin] = {BoundaryType::Neumann, 0.0};
    per_axis[Face::YMax] = {BoundaryType::Neumann, 0.0};
    per_axis.validate();
    CHECK(per_axis.periodic_axis(0));
    CHECK(!per_axis.periodic_axis(1));
    CHECK(per_axis.periodic_axis(2));

    CHECK(boundary_type_from_string("neumann") == BoundaryType::Neumann);
    CHECK_THROWS_AS(boundary_type_from_string("unknown"), std::invalid_argument);
}
