#pragma once

#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <vector>

#include "maxwell/types/problem.hpp"

namespace maxwell {

// Minimal dependency-free INI-like configuration:
//   [section]
//   key = value        # comment
// Section and key names are case-insensitive; values are kept as written.
class Config {
public:
    [[nodiscard]] static Config from_string(std::string_view text);
    [[nodiscard]] static Config from_file(const std::filesystem::path& path);

    [[nodiscard]] bool has(std::string_view section, std::string_view key) const;
    [[nodiscard]] std::vector<std::string> section_names() const;
    [[nodiscard]] std::vector<std::string> keys(std::string_view section) const;

    // Throws std::runtime_error if the key is missing.
    [[nodiscard]] std::string get_string(std::string_view section, std::string_view key) const;
    [[nodiscard]] std::string get_string(std::string_view section, std::string_view key,
                                         std::string default_value) const;

    [[nodiscard]] const std::map<std::string, std::string>* section(std::string_view name) const;

private:
    std::map<std::string, std::map<std::string, std::string>> sections_;
};

// Builds a full problem description from a config. Relative file paths are
// resolved against `base_dir` (usually the directory of the config file).
[[nodiscard]] ProblemConfig problem_config_from_config(const Config& config,
                                                       const std::filesystem::path& base_dir = {});

// Loads a .cfg file and builds the problem description.
[[nodiscard]] ProblemConfig load_problem_config(const std::filesystem::path& path);

}  // namespace maxwell
