#include "maxwell/config/config.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace maxwell {

namespace {

[[nodiscard]] std::string trim(std::string_view text) {
    std::size_t begin = 0;
    while (begin < text.size() && std::isspace(static_cast<unsigned char>(text[begin]))) ++begin;
    std::size_t end = text.size();
    while (end > begin && std::isspace(static_cast<unsigned char>(text[end - 1]))) --end;
    return std::string(text.substr(begin, end - begin));
}

[[nodiscard]] std::string lower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

}  // namespace

Config Config::from_string(std::string_view text) {
    Config config;
    std::string current_section;
    std::size_t line_number = 0;
    std::size_t position = 0;

    while (position <= text.size()) {
        const std::size_t end = text.find('\n', position);
        std::string line(text.substr(position, end == std::string_view::npos ? end : end - position));
        ++line_number;

        if (line_number == 1 && line.size() >= 3 &&
            static_cast<unsigned char>(line[0]) == 0xEF &&
            static_cast<unsigned char>(line[1]) == 0xBB &&
            static_cast<unsigned char>(line[2]) == 0xBF) {
            line.erase(0, 3);
        }

        line = trim(line);
        const std::size_t comment = line.find_first_of("#;");
        if (comment != std::string::npos) line = trim(line.substr(0, comment));
        if (line.empty()) {
            if (end == std::string_view::npos) break;
            position = end + 1;
            continue;
        }

        const std::string prefix = "config: line " + std::to_string(line_number) + ": ";

        if (line.front() == '[') {
            if (line.back() != ']') throw std::runtime_error(prefix + "malformed section header");
            const std::string name = lower(trim(line.substr(1, line.size() - 2)));
            if (name.empty()) throw std::runtime_error(prefix + "empty section name");
            current_section = name;
            config.sections_[name];
        } else {
            const std::size_t equals = line.find('=');
            if (equals == std::string::npos) {
                throw std::runtime_error(prefix + "expected 'key = value'");
            }
            const std::string key = lower(trim(line.substr(0, equals)));
            const std::string value = trim(line.substr(equals + 1));
            if (key.empty()) throw std::runtime_error(prefix + "empty key");
            if (value.empty()) throw std::runtime_error(prefix + "empty value for key '" + key + "'");
            if (current_section.empty()) {
                throw std::runtime_error(prefix + "key '" + key + "' is outside any section");
            }
            auto& entries = config.sections_[current_section];
            if (entries.contains(key)) {
                throw std::runtime_error(prefix + "duplicate key '" + key + "' in section [" +
                                         current_section + "]");
            }
            entries.emplace(key, value);
        }

        if (end == std::string_view::npos) break;
        position = end + 1;
    }

    return config;
}

Config Config::from_file(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("config: cannot open file: " + path.string());
    std::ostringstream buffer;
    buffer << in.rdbuf();
    try {
        return from_string(buffer.str());
    } catch (const std::exception& error) {
        throw std::runtime_error("config " + path.string() + ": " + error.what());
    }
}

bool Config::has(std::string_view section, std::string_view key) const {
    const auto* entries = this->section(section);
    return entries != nullptr && entries->contains(lower(std::string(key)));
}

std::vector<std::string> Config::section_names() const {
    std::vector<std::string> names;
    names.reserve(sections_.size());
    for (const auto& [name, entries] : sections_) names.push_back(name);
    return names;
}

std::vector<std::string> Config::keys(std::string_view section) const {
    std::vector<std::string> result;
    if (const auto* entries = this->section(section)) {
        for (const auto& [key, value] : *entries) result.push_back(key);
    }
    return result;
}

std::string Config::get_string(std::string_view section, std::string_view key) const {
    const auto* entries = this->section(section);
    const std::string normalized_key = lower(std::string(key));
    if (entries == nullptr || !entries->contains(normalized_key)) {
        throw std::runtime_error("config: missing key '" + std::string(key) + "' in section [" +
                                 std::string(section) + "]");
    }
    return entries->at(normalized_key);
}

std::string Config::get_string(std::string_view section, std::string_view key,
                               std::string default_value) const {
    if (!has(section, key)) return default_value;
    return get_string(section, key);
}

const std::map<std::string, std::string>* Config::section(std::string_view name) const {
    const auto it = sections_.find(lower(std::string(name)));
    return it == sections_.end() ? nullptr : &it->second;
}

}  // namespace maxwell
