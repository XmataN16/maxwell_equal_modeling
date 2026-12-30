#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string_view>

#include "maxwell/config/config.hpp"
#include "maxwell/solver/solver_factory.hpp"
#include "maxwell/solvers/wave_solver.hpp"

namespace {

void print_usage(const char* program) {
    std::cerr << "Usage: " << program << " <config.cfg>\n";
}

void print_problem(const maxwell::ProblemConfig& config) {
    const maxwell::StructuredGrid3D& grid = config.grid;
    std::cout << "solver: " << maxwell::to_string(config.solver) << '\n';
    std::cout << "grid: " << grid.nx() << " x " << grid.ny() << " x " << grid.nz() << " nodes, "
              << "h = (" << grid.dx() << ", " << grid.dy() << ", " << grid.dz() << ")\n";
    std::cout << "boundaries:";
    for (const maxwell::Face face : maxwell::all_faces) {
        const auto& bc = config.boundaries[face];
        std::cout << ' ' << maxwell::to_string(bc.type);
        if (bc.type == maxwell::BoundaryType::Dirichlet ||
            bc.type == maxwell::BoundaryType::Neumann) {
            std::cout << '(' << bc.value << ')';
        }
    }
    std::cout << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        print_usage(argc > 0 ? argv[0] : "maxwell_app");
        return 1;
    }

    try {
        const maxwell::ProblemConfig config = maxwell::load_problem_config(argv[1]);
        print_problem(config);

        const auto solver = maxwell::SolverFactory::create(config);
        std::cout << "backend: " << solver->name() << '\n';

        solver->initialize();
        if (const auto* wave = dynamic_cast<const maxwell::WaveSolver*>(solver.get())) {
            std::cout << "dt = " << std::setprecision(6) << wave->time_step() << " s\n";
        }

        solver->run();
        if (const auto* wave = dynamic_cast<const maxwell::WaveSolver*>(solver.get())) {
            std::cout << "done: " << wave->iterations_done() << " steps, t = " << wave->current_time()
                      << " s, max|u| = " << wave->displacement().max() << '\n';
        } else {
            std::cout << "done: " << solver->iterations_done() << " iterations\n";
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
