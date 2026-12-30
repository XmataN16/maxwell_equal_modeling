#include "maxwell/io/binary_io.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace maxwell::io {

namespace {

static_assert(std::endian::native == std::endian::little,
              "binary field format assumes a little-endian host");
static_assert(sizeof(Real) == sizeof(double), "binary field format assumes 64-bit Real");

constexpr std::uint32_t dtype_float64 = 1;
constexpr std::size_t header_size = 8 + 4 + 4 + 4 + 4 + 8 + 8 + 8;  // 48 bytes

struct Header {
    std::uint32_t version = field_binary_version;
    std::uint32_t dtype = dtype_float64;
    std::uint32_t components = 1;
    std::uint32_t reserved = 0;
    std::uint64_t nx = 0;
    std::uint64_t ny = 0;
    std::uint64_t nz = 0;
};

[[nodiscard]] std::string path_text(const std::filesystem::path& path) {
    return path.string();
}

template <typename T>
void write_pod(std::ofstream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

template <typename T>
void read_pod(std::ifstream& in, T& value) {
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
}

[[nodiscard]] std::uint64_t checked_node_count(const Header& header) {
    if (header.nx == 0 || header.ny == 0 || header.nz == 0) {
        throw std::runtime_error("binary_io: invalid grid shape (zero dimension)");
    }
    const std::uint64_t max = std::numeric_limits<std::uint64_t>::max();
    if (header.nx > max / header.ny) throw std::runtime_error("binary_io: grid is too large");
    const std::uint64_t xy = header.nx * header.ny;
    if (xy > max / header.nz) throw std::runtime_error("binary_io: grid is too large");
    const std::uint64_t count = xy * header.nz;
    if (count > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
        throw std::runtime_error("binary_io: grid is too large for this platform");
    }
    return count;
}

void write_header(std::ofstream& out, const Header& header) {
    const char magic[8] = {'M', 'X', 'W', 'F', 'I', 'E', 'L', 'D'};
    out.write(magic, sizeof(magic));
    write_pod(out, header.version);
    write_pod(out, header.dtype);
    write_pod(out, header.components);
    write_pod(out, header.reserved);
    write_pod(out, header.nx);
    write_pod(out, header.ny);
    write_pod(out, header.nz);
}

[[nodiscard]] Header read_header(std::ifstream& in, const std::filesystem::path& path) {
    char magic[8] = {};
    in.read(magic, sizeof(magic));
    if (!in || std::memcmp(magic, field_binary_magic, sizeof(magic)) != 0) {
        throw std::runtime_error("binary_io: not a field file (bad magic): " + path_text(path));
    }

    Header header;
    read_pod(in, header.version);
    read_pod(in, header.dtype);
    read_pod(in, header.components);
    read_pod(in, header.reserved);
    read_pod(in, header.nx);
    read_pod(in, header.ny);
    read_pod(in, header.nz);
    if (!in) {
        throw std::runtime_error("binary_io: truncated header: " + path_text(path));
    }
    if (header.version != field_binary_version) {
        throw std::runtime_error("binary_io: unsupported format version " +
                                 std::to_string(header.version) + ": " + path_text(path));
    }
    if (header.dtype != dtype_float64) {
        throw std::runtime_error("binary_io: unsupported data type: " + path_text(path));
    }
    return header;
}

void verify_file_size(std::ifstream& in, const Header& header, std::uint64_t node_count,
                      const std::filesystem::path& path) {
    const std::uint64_t expected =
        static_cast<std::uint64_t>(header_size) +
        static_cast<std::uint64_t>(header.components) * node_count * sizeof(double);
    in.seekg(0, std::ios::end);
    const std::streamoff actual = in.tellg();
    if (actual < 0 || static_cast<std::uint64_t>(actual) != expected) {
        throw std::runtime_error("binary_io: file size does not match the header: " +
                                 path_text(path));
    }
    in.seekg(static_cast<std::streamoff>(header_size), std::ios::beg);
}

void write_payload(std::ofstream& out, const Header& header, const ScalarField3D* const* components,
                   std::size_t component_count) {
    for (std::size_t c = 0; c < component_count; ++c) {
        const Real* data = components[c]->data();
        const std::size_t count = components[c]->size();
        static_assert(sizeof(Real) == sizeof(double));
        out.write(reinterpret_cast<const char*>(data),
                  static_cast<std::streamsize>(count * sizeof(Real)));
        if (!out) throw std::runtime_error("binary_io: failed while writing field data");
    }
    (void)header;
}

[[nodiscard]] std::ifstream open_input(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("binary_io: cannot open file for reading: " + path_text(path));
    return in;
}

std::ofstream open_output(const std::filesystem::path& path) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("binary_io: cannot open file for writing: " + path_text(path));
    return out;
}

}  // namespace

void save_scalar_field(const std::filesystem::path& path, const ScalarField3D& field) {
    Header header;
    header.components = 1;
    header.nx = field.nx();
    header.ny = field.ny();
    header.nz = field.nz();
    (void)checked_node_count(header);

    std::ofstream out = open_output(path);
    write_header(out, header);
    const ScalarField3D* components[1] = {&field};
    write_payload(out, header, components, 1);
    if (!out) throw std::runtime_error("binary_io: failed while writing: " + path_text(path));
}

ScalarField3D load_scalar_field(const std::filesystem::path& path) {
    std::ifstream in = open_input(path);
    Header header = read_header(in, path);
    if (header.components != 1) {
        throw std::runtime_error("binary_io: expected a scalar field (1 component), got " +
                                 std::to_string(header.components) + ": " + path_text(path));
    }
    const std::uint64_t count = checked_node_count(header);
    verify_file_size(in, header, count, path);

    ScalarField3D field(GridShape{static_cast<std::size_t>(header.nx),
                                  static_cast<std::size_t>(header.ny),
                                  static_cast<std::size_t>(header.nz)});
    in.read(reinterpret_cast<char*>(field.data()),
            static_cast<std::streamsize>(field.size() * sizeof(Real)));
    if (!in) throw std::runtime_error("binary_io: truncated field data: " + path_text(path));
    return field;
}

void save_vector_field(const std::filesystem::path& path, const VectorField3D& field) {
    Header header;
    header.components = 3;
    header.nx = field.shape().nx;
    header.ny = field.shape().ny;
    header.nz = field.shape().nz;
    (void)checked_node_count(header);

    std::ofstream out = open_output(path);
    write_header(out, header);
    const ScalarField3D* components[3] = {&field.x(), &field.y(), &field.z()};
    write_payload(out, header, components, 3);
    if (!out) throw std::runtime_error("binary_io: failed while writing: " + path_text(path));
}

VectorField3D load_vector_field(const std::filesystem::path& path) {
    std::ifstream in = open_input(path);
    Header header = read_header(in, path);
    if (header.components != 3) {
        throw std::runtime_error("binary_io: expected a vector field (3 components), got " +
                                 std::to_string(header.components) + ": " + path_text(path));
    }
    const std::uint64_t count = checked_node_count(header);
    verify_file_size(in, header, count, path);

    const GridShape shape{static_cast<std::size_t>(header.nx), static_cast<std::size_t>(header.ny),
                          static_cast<std::size_t>(header.nz)};
    VectorField3D field(shape);
    for (std::size_t c = 0; c < 3; ++c) {
        ScalarField3D& component = field.component(c);
        in.read(reinterpret_cast<char*>(component.data()),
                static_cast<std::streamsize>(component.size() * sizeof(Real)));
        if (!in) throw std::runtime_error("binary_io: truncated field data: " + path_text(path));
    }
    return field;
}

}  // namespace maxwell::io
