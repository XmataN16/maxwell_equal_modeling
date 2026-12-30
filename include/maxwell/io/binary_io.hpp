#pragma once

#include <filesystem>

#include "maxwell/types/field.hpp"

// Compact binary field format (little-endian, float64), ".mxwf":
//
//   offset  size  contents
//   0       8     magic "MXWFIELD"
//   8       4     uint32 version = 1
//   12      4     uint32 dtype   = 1 (float64)
//   16      4     uint32 components (1 = scalar, 3 = vector)
//   20      4     uint32 reserved = 0
//   24      8     uint64 nx
//   32      8     uint64 ny
//   40      8     uint64 nz
//   48      ...   float64 data: x fastest, nodes in order
//                 i + nx * (j + ny * k); vector components stored one
//                 after another (x block, y block, z block).
//
// The header is fixed-size and written field by field, so there is no struct
// padding dependency. Binary I/O is used for large field arrays; human-editable
// parameters live in text config files.
namespace maxwell::io {

inline constexpr const char* field_binary_magic = "MXWFIELD";
inline constexpr unsigned field_binary_version = 1;

void save_scalar_field(const std::filesystem::path& path, const ScalarField3D& field);
[[nodiscard]] ScalarField3D load_scalar_field(const std::filesystem::path& path);

void save_vector_field(const std::filesystem::path& path, const VectorField3D& field);
[[nodiscard]] VectorField3D load_vector_field(const std::filesystem::path& path);

}  // namespace maxwell::io
