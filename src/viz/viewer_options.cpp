#include "maxwell/viz/viewer.hpp"

#include <charconv>
#include <sstream>
#include <stdexcept>
#include <string>

namespace maxwell::viz {

namespace {

constexpr int kMinWidth = 480;
constexpr int kMinHeight = 320;
constexpr int kMaxWidth = 7680;
constexpr int kMaxHeight = 4320;

int parse_int(std::string_view text, const char* what) {
    int value = 0;
    const char* begin = text.data();
    const char* end = begin + text.size();
    const auto result = std::from_chars(begin, end, value);
    if (text.empty() || result.ec != std::errc{} || result.ptr != end) {
        throw std::invalid_argument(std::string("invalid ") + what + ": '" + std::string(text) +
                                    "'");
    }
    return value;
}

std::size_t parse_positive_size(std::string_view text, const char* what) {
    std::size_t value = 0;
    const char* begin = text.data();
    const char* end = begin + text.size();
    const auto result = std::from_chars(begin, end, value);
    if (text.empty() || result.ec != std::errc{} || result.ptr != end || value == 0) {
        throw std::invalid_argument(std::string("invalid ") + what + ": '" + std::string(text) +
                                    "' (expected a positive integer)");
    }
    return value;
}

void parse_size(std::string_view text, ViewerOptions& options) {
    const std::size_t separator = text.find('x');
    if (separator == std::string_view::npos || text.find('x', separator + 1) != std::string_view::npos) {
        throw std::invalid_argument("invalid --size value: '" + std::string(text) +
                                    "' (expected WIDTHxHEIGHT, e.g. 1280x800)");
    }
    const int width = parse_int(text.substr(0, separator), "window width");
    const int height = parse_int(text.substr(separator + 1), "window height");
    if (width < kMinWidth || width > kMaxWidth || height < kMinHeight || height > kMaxHeight) {
        std::ostringstream message;
        message << "window size " << width << 'x' << height << " is outside the supported range "
                << kMinWidth << 'x' << kMinHeight << " .. " << kMaxWidth << 'x' << kMaxHeight;
        throw std::invalid_argument(message.str());
    }
    options.width = width;
    options.height = height;
}

}  // namespace

ViewerArgs parse_viewer_args(int argc, char** argv) {
    ViewerArgs args;
    bool has_config = false;

    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i] != nullptr ? argv[i] : "";
        auto next_value = [&](const char* option) -> std::string_view {
            if (i + 1 >= argc || argv[i + 1] == nullptr || argv[i + 1][0] == '\0') {
                throw std::invalid_argument(std::string("missing value for ") + option);
            }
            return argv[++i];
        };

        if (arg == "-h" || arg == "--help") {
            args.help = true;
            return args;
        }
        if (arg == "--size") {
            parse_size(next_value("--size"), args.options);
        } else if (arg == "--frames") {
            args.options.max_frames = parse_positive_size(next_value("--frames"), "--frames");
        } else if (arg == "--screenshot") {
            args.options.screenshot = std::filesystem::path(next_value("--screenshot"));
        } else if (!arg.empty() && arg.front() == '-') {
            throw std::invalid_argument("unknown option: '" + std::string(arg) + "'");
        } else if (has_config) {
            throw std::invalid_argument("more than one configuration file was given");
        } else {
            if (arg.empty()) throw std::invalid_argument("configuration file path is empty");
            args.config_path = std::filesystem::path(arg);
            has_config = true;
        }
    }

    if (!has_config) {
        throw std::invalid_argument("missing configuration file");
    }
    return args;
}

std::string viewer_usage(std::string_view program) {
    std::ostringstream out;
    out << "Usage: " << program << " <config.cfg> [options]\n"
        << "\n"
        << "Options:\n"
        << "  --size <W>x<H>       Initial window size (default: 1280x800)\n"
        << "  --frames <N>         Render N frames and exit (for smoke tests)\n"
        << "  --screenshot <file>  Save the last rendered frame as binary PPM (P6)\n"
        << "  -h, --help           Show this help\n"
        << "\n"
        << "Controls:\n"
        << "  LMB drag             Orbit camera\n"
        << "  RMB / MMB drag       Pan camera\n"
        << "  Mouse wheel          Zoom\n"
        << "  R / Home             Reset view\n"
        << "  Esc                  Quit\n";
    return out.str();
}

}  // namespace maxwell::viz
