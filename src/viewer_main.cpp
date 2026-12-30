#include <exception>
#include <iostream>
#include <string_view>

#include "maxwell/viz/viewer.hpp"

int main(int argc, char** argv) {
    const std::string_view program = argc > 0 && argv[0] != nullptr ? argv[0] : "maxwell_viewer";

    maxwell::viz::ViewerArgs args;
    try {
        args = maxwell::viz::parse_viewer_args(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << "\n\n"
                  << maxwell::viz::viewer_usage(program);
        return 1;
    }
    if (args.help) {
        std::cout << maxwell::viz::viewer_usage(program);
        return 0;
    }

    try {
        maxwell::viz::run_viewer(args.config_path, args.options);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
