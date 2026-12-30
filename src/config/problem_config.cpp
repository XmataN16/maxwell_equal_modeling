#include "maxwell/config/config.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "maxwell/io/binary_io.hpp"

namespace maxwell {

namespace {

[[nodiscard]] std::vector<std::string> split_tokens(std::string_view text) {
    std::string normalized(text);
    std::replace(normalized.begin(), normalized.end(), ',', ' ');
    std::istringstream stream(normalized);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) tokens.push_back(token);
    return tokens;
}

[[nodiscard]] std::string lower_copy(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

[[nodiscard]] Real parse_real_token(const std::string& token, const std::string& context) {
    Real value = 0.0;
    const char* begin = token.data();
    const char* end = begin + token.size();
    const auto [ptr, ec] = std::from_chars(begin, end, value);
    if (ec != std::errc{} || ptr != end || !std::isfinite(value)) {
        throw std::runtime_error("config: " + context + ": expected a finite number, got '" + token +
                                 "'");
    }
    return value;
}

[[nodiscard]] Real parse_real(const std::string& text, const std::string& context) {
    const auto tokens = split_tokens(text);
    if (tokens.size() != 1) {
        throw std::runtime_error("config: " + context + ": expected a single number, got '" + text +
                                 "'");
    }
    return parse_real_token(tokens[0], context);
}

[[nodiscard]] std::size_t parse_size(const std::string& text, const std::string& context) {
    const auto tokens = split_tokens(text);
    if (tokens.size() != 1) {
        throw std::runtime_error("config: " + context + ": expected a non-negative integer, got '" +
                                 text + "'");
    }
    unsigned long long value = 0;
    const std::string& token = tokens[0];
    const auto [ptr, ec] = std::from_chars(token.data(), token.data() + token.size(), value);
    if (ec != std::errc{} || ptr != token.data() + token.size() ||
        value > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error("config: " + context + ": expected a non-negative integer, got '" +
                                 token + "'");
    }
    return static_cast<std::size_t>(value);
}

// Accepts one number (x only, y = z = 0) or three comma/space separated numbers.
[[nodiscard]] Vec3 parse_vec3(const std::string& text, const std::string& context) {
    const auto tokens = split_tokens(text);
    if (tokens.size() == 1) return {parse_real_token(tokens[0], context), 0.0, 0.0};
    if (tokens.size() == 3) {
        return {parse_real_token(tokens[0], context), parse_real_token(tokens[1], context),
                parse_real_token(tokens[2], context)};
    }
    throw std::runtime_error("config: " + context + ": expected 1 or 3 numbers, got '" + text + "'");
}

void validate_keys(const Config& config, std::string_view section,
                   std::initializer_list<std::string_view> allowed) {
    for (const std::string& key : config.keys(section)) {
        bool known = false;
        for (const std::string_view candidate : allowed) {
            if (key == candidate) {
                known = true;
                break;
            }
        }
        if (!known) {
            throw std::runtime_error("config: unknown key '" + key + "' in section [" +
                                     std::string(section) + "]");
        }
    }
}

[[nodiscard]] std::filesystem::path resolve_path(const std::filesystem::path& base_dir,
                                                 const std::filesystem::path& path) {
    if (path.is_relative() && !base_dir.empty()) return (base_dir / path).lexically_normal();
    return path;
}

[[nodiscard]] ScalarField3D load_field_for_grid(const std::filesystem::path& path,
                                                const GridShape& shape, const std::string& context) {
    ScalarField3D field = io::load_scalar_field(path);
    if (!(field.shape() == shape)) {
        throw std::runtime_error("config: " + context + ": field dimensions in '" + path.string() +
                                 "' do not match the grid");
    }
    return field;
}

[[nodiscard]] ProblemConfig parse_config(const Config& config,
                                         const std::filesystem::path& base_dir) {
    // ---- [solver] ----
    validate_keys(config, "solver", {"type"});
    const std::string solver_text = lower_copy(config.get_string("solver", "type"));
    SolverKind kind;
    try {
        kind = solver_kind_from_string(solver_text);
    } catch (const std::invalid_argument& error) {
        throw std::runtime_error("config: [solver] type: " + std::string(error.what()));
    }

    ProblemConfig problem;
    problem.solver = kind;

    // ---- [grid] ----
    validate_keys(config, "grid",
                  {"nx", "ny", "nz", "xmin", "xmax", "ymin", "ymax", "zmin", "zmax", "dx", "dy",
                   "dz"});
    const GridShape shape{parse_size(config.get_string("grid", "nx"), "[grid] nx"),
                          parse_size(config.get_string("grid", "ny"), "[grid] ny"),
                          parse_size(config.get_string("grid", "nz"), "[grid] nz")};
    if (shape.empty()) throw std::runtime_error("config: [grid] nx, ny, nz must be positive");

    const bool spacing_mode = config.has("grid", "dx") || config.has("grid", "dy") ||
                              config.has("grid", "dz");
    try {
        if (spacing_mode) {
            for (const std::string_view bound : {"xmax", "ymax", "zmax"}) {
                if (config.has("grid", bound)) {
                    throw std::runtime_error(
                        "config: [grid] use either dx/dy/dz (with optional xmin/ymin/zmin) or "
                        "xmin..zmax bounds, not both");
                }
            }
            const GridSpacing spacing{
                parse_real(config.get_string("grid", "dx"), "[grid] dx"),
                parse_real(config.get_string("grid", "dy"), "[grid] dy"),
                parse_real(config.get_string("grid", "dz"), "[grid] dz")};
            const Vec3 origin{
                config.has("grid", "xmin") ? parse_real(config.get_string("grid", "xmin"), "[grid] xmin")
                                           : 0.0,
                config.has("grid", "ymin") ? parse_real(config.get_string("grid", "ymin"), "[grid] ymin")
                                           : 0.0,
                config.has("grid", "zmin") ? parse_real(config.get_string("grid", "zmin"), "[grid] zmin")
                                           : 0.0};
            problem.grid = StructuredGrid3D(shape, spacing, origin);
        } else {
            Box3D bounds;
            bounds.min = {parse_real(config.get_string("grid", "xmin"), "[grid] xmin"),
                          parse_real(config.get_string("grid", "ymin"), "[grid] ymin"),
                          parse_real(config.get_string("grid", "zmin"), "[grid] zmin")};
            bounds.max = {parse_real(config.get_string("grid", "xmax"), "[grid] xmax"),
                          parse_real(config.get_string("grid", "ymax"), "[grid] ymax"),
                          parse_real(config.get_string("grid", "zmax"), "[grid] zmax")};
            problem.grid = StructuredGrid3D::from_bounds(shape, bounds, true);
        }
    } catch (const std::invalid_argument& error) {
        throw std::runtime_error("config: [grid] " + std::string(error.what()));
    }

    // ---- [boundary] ----
    if (config.section("boundary") != nullptr) {
        validate_keys(config, "boundary", {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"});
        const std::pair<std::string_view, Face> face_keys[] = {
            {"xmin", Face::XMin}, {"xmax", Face::XMax}, {"ymin", Face::YMin},
            {"ymax", Face::YMax}, {"zmin", Face::ZMin}, {"zmax", Face::ZMax}};
        for (const auto& [key, face] : face_keys) {
            if (!config.has("boundary", key)) continue;
            const std::string text = config.get_string("boundary", key);
            const auto tokens = split_tokens(text);
            const std::string context = "[boundary] " + std::string(key);
            if (tokens.empty() || tokens.size() > 2) {
                throw std::runtime_error("config: " + context +
                                         ": expected '<type> [value]', got '" + text + "'");
            }
            try {
                BoundaryType type = boundary_type_from_string(lower_copy(tokens[0]));
                Real value = 0.0;
                if (tokens.size() == 2) {
                    if (type == BoundaryType::Periodic || type == BoundaryType::Absorbing) {
                        throw std::invalid_argument(std::string("boundary type '") + tokens[0] +
                                                    "' does not take a value");
                    }
                    value = parse_real_token(tokens[1], context);
                }
                problem.boundaries[face] = {type, value};
            } catch (const std::invalid_argument& error) {
                throw std::runtime_error("config: " + context + ": " + error.what());
            }
        }
    }
    try {
        problem.boundaries.validate();
    } catch (const std::invalid_argument& error) {
        throw std::runtime_error("config: [boundary] " + std::string(error.what()));
    }

    // ---- [material] ----
    if (config.section("material") != nullptr) {
        validate_keys(config, "material",
                      {"epsilon_r", "mu_r", "sigma", "epsilon_file", "mu_file", "sigma_file"});
        const std::pair<const char*, const char*> fields[] = {
            {"epsilon_r", "epsilon_file"}, {"mu_r", "mu_file"}, {"sigma", "sigma_file"}};
        ScalarField3D* targets[] = {&problem.medium.epsilon_r, &problem.medium.mu_r,
                                    &problem.medium.sigma};
        const Real defaults[] = {1.0, 1.0, 0.0};

        for (std::size_t index = 0; index < 3; ++index) {
            const std::string value_key = fields[index].first;
            const std::string file_key = fields[index].second;
            const bool has_value = config.has("material", value_key);
            const bool has_file = config.has("material", file_key);
            if (has_value && has_file) {
                throw std::runtime_error("config: [material] specify either " + value_key + " or " +
                                         file_key + ", not both");
            }
            if (has_file) {
                const std::filesystem::path path =
                    resolve_path(base_dir, config.get_string("material", file_key));
                try {
                    *targets[index] =
                        load_field_for_grid(path, shape, "[material] " + file_key);
                } catch (const std::exception& error) {
                    throw std::runtime_error("config: [material] " + file_key + ": " +
                                             std::string(error.what()));
                }
            } else if (has_value) {
                const Real value =
                    parse_real(config.get_string("material", value_key), "[material] " + value_key);
                *targets[index] = ScalarField3D(shape, value);
            } else {
                *targets[index] = ScalarField3D(shape, defaults[index]);
            }
        }
        try {
            problem.medium.validate(shape);
        } catch (const std::invalid_argument& error) {
            throw std::runtime_error("config: [material] " + std::string(error.what()));
        }
    } else {
        problem.medium = Medium::uniform(shape);
    }

    // ---- solver-specific sections ----
    auto parse_initializer = [&](const std::string& section) -> FieldInitializer {
        if (config.section(section) == nullptr) return FieldInitializer::zero();
        validate_keys(config, section,
                      {"type", "amplitude", "center", "width", "wave_vector", "phase", "file"});

        const std::string type_text = lower_copy(config.get_string(section, "type"));
        InitialProfile profile;
        try {
            profile = initial_profile_from_string(type_text);
        } catch (const std::invalid_argument& error) {
            throw std::runtime_error("config: [" + section + "] type: " + std::string(error.what()));
        }
        const std::string prefix = "[" + section + "] ";

        auto amplitude = [&]() {
            if (!config.has(section, "amplitude")) {
                throw std::runtime_error("config: " + prefix + "amplitude is required for type '" +
                                         type_text + "'");
            }
            return parse_vec3(config.get_string(section, "amplitude"), prefix + "amplitude");
        };
        auto center = [&]() {
            if (!config.has(section, "center")) {
                throw std::runtime_error("config: " + prefix + "center is required for type '" +
                                         type_text + "'");
            }
            return parse_vec3(config.get_string(section, "center"), prefix + "center");
        };

        switch (profile) {
            case InitialProfile::Zero:
                return FieldInitializer::zero();
            case InitialProfile::Constant: {
                const Vec3 a = amplitude();
                return FieldInitializer::constant(a);
            }
            case InitialProfile::Gaussian: {
                const Vec3 a = amplitude();
                const Vec3 c = config.has(section, "center")
                                   ? parse_vec3(config.get_string(section, "center"), prefix + "center")
                                   : Vec3{};
                const Vec3 w = config.has(section, "width")
                                   ? parse_vec3(config.get_string(section, "width"), prefix + "width")
                                   : Vec3{1.0, 1.0, 1.0};
                if (!(w.x > 0.0) || !(w.y > 0.0) || !(w.z > 0.0)) {
                    throw std::runtime_error("config: " + prefix + "width must be > 0");
                }
                return FieldInitializer::gaussian(a, c, w);
            }
            case InitialProfile::PlaneWave: {
                const Vec3 a = amplitude();
                if (!config.has(section, "wave_vector")) {
                    throw std::runtime_error("config: " + prefix +
                                             "wave_vector is required for type 'plane_wave'");
                }
                const Vec3 k =
                    parse_vec3(config.get_string(section, "wave_vector"), prefix + "wave_vector");
                const Real phase =
                    config.has(section, "phase")
                        ? parse_real(config.get_string(section, "phase"), prefix + "phase")
                        : 0.0;
                return FieldInitializer::plane_wave(a, k, phase);
            }
            case InitialProfile::PointSource:
                return FieldInitializer::point_source(center());
            case InitialProfile::FromFile: {
                if (!config.has(section, "file")) {
                    throw std::runtime_error("config: " + prefix + "file is required for type 'from_file'");
                }
                return FieldInitializer::from_file(
                    resolve_path(base_dir, config.get_string(section, "file")));
            }
        }
        throw std::logic_error("unreachable initial profile");
    };

    std::set<std::string, std::less<>> allowed_sections = {"solver", "grid", "material", "boundary"};

    const auto parse_dt_and_steps = [&](const std::string& section, Real& dt, std::size_t& steps) {
        if (config.section(section) == nullptr) return;
        validate_keys(config, section, {"dt", "steps"});
        if (config.has(section, "dt")) {
            dt = parse_real(config.get_string(section, "dt"), "[" + section + "] dt");
            if (dt < 0.0) throw std::runtime_error("config: [" + section + "] dt must be >= 0");
        }
        if (config.has(section, "steps")) {
            steps = parse_size(config.get_string(section, "steps"), "[" + section + "] steps");
            if (steps == 0) throw std::runtime_error("config: [" + section + "] steps must be > 0");
        }
    };

    switch (kind) {
        case SolverKind::Wave:
            allowed_sections.insert({"wave", "wave.u", "wave.u_dot"});
            parse_dt_and_steps("wave", problem.wave.dt, problem.wave.steps);
            problem.wave.u = parse_initializer("wave.u");
            problem.wave.u_dot = parse_initializer("wave.u_dot");
            break;

        case SolverKind::Maxwell:
            allowed_sections.insert({"maxwell", "maxwell.e", "maxwell.h"});
            parse_dt_and_steps("maxwell", problem.maxwell.dt, problem.maxwell.steps);
            problem.maxwell.e = parse_initializer("maxwell.e");
            problem.maxwell.h = parse_initializer("maxwell.h");
            break;

        case SolverKind::Eikonal:
            allowed_sections.insert("eikonal");
            if (config.section("eikonal") != nullptr) {
                validate_keys(config, "eikonal",
                              {"source", "tolerance", "max_iterations", "initial_t_file"});
                const bool has_source = config.has("eikonal", "source");
                const bool has_file = config.has("eikonal", "initial_t_file");
                if (has_source && has_file) {
                    throw std::runtime_error(
                        "config: [eikonal] specify either source or initial_t_file, not both");
                }
                if (has_file) {
                    problem.eikonal.initial_t = FieldInitializer::from_file(
                        resolve_path(base_dir, config.get_string("eikonal", "initial_t_file")));
                } else if (has_source) {
                    problem.eikonal.initial_t = FieldInitializer::point_source(
                        parse_vec3(config.get_string("eikonal", "source"), "[eikonal] source"));
                } else {
                    throw std::runtime_error(
                        "config: [eikonal] source (or initial_t_file) is required");
                }
                if (config.has("eikonal", "tolerance")) {
                    problem.eikonal.tolerance =
                        parse_real(config.get_string("eikonal", "tolerance"), "[eikonal] tolerance");
                    if (!(problem.eikonal.tolerance > 0.0)) {
                        throw std::runtime_error("config: [eikonal] tolerance must be > 0");
                    }
                }
                if (config.has("eikonal", "max_iterations")) {
                    problem.eikonal.max_iterations = parse_size(
                        config.get_string("eikonal", "max_iterations"), "[eikonal] max_iterations");
                    if (problem.eikonal.max_iterations == 0) {
                        throw std::runtime_error("config: [eikonal] max_iterations must be > 0");
                    }
                }
            } else {
                throw std::runtime_error("config: section [eikonal] is required for eikonal solver");
            }
            break;
    }

    for (const std::string& section : config.section_names()) {
        if (!allowed_sections.contains(section)) {
            throw std::runtime_error("config: section [" + section + "] is not used by solver '" +
                                     std::string(to_string(kind)) + "'");
        }
    }

    return problem;
}

}  // namespace

ProblemConfig problem_config_from_config(const Config& config,
                                         const std::filesystem::path& base_dir) {
    return parse_config(config, base_dir);
}

ProblemConfig load_problem_config(const std::filesystem::path& path) {
    const Config config = Config::from_file(path);
    return parse_config(config, path.parent_path());
}

}  // namespace maxwell
