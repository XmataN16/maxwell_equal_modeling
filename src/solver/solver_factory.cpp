#include "maxwell/solver/solver_factory.hpp"

#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "maxwell/solvers/eikonal_solver.hpp"
#include "maxwell/solvers/maxwell_solver.hpp"
#include "maxwell/solvers/wave_solver.hpp"

namespace maxwell {

namespace {

using Registry = std::map<SolverKind, SolverFactory::Creator>;

Registry make_builtin_registry() {
    Registry registry;
    registry.emplace(SolverKind::Maxwell,
                     [](const ProblemConfig& config) -> std::unique_ptr<ISolver> {
                         return std::make_unique<MaxwellSolver>(config);
                     });
    registry.emplace(SolverKind::Wave,
                     [](const ProblemConfig& config) -> std::unique_ptr<ISolver> {
                         return std::make_unique<WaveSolver>(config);
                     });
    registry.emplace(SolverKind::Eikonal,
                     [](const ProblemConfig& config) -> std::unique_ptr<ISolver> {
                         return std::make_unique<EikonalSolver>(config);
                     });
    return registry;
}

Registry& registry() {
    static Registry instance = make_builtin_registry();
    return instance;
}

}  // namespace

std::unique_ptr<ISolver> SolverFactory::create(const ProblemConfig& config) {
    Registry& creators = registry();
    const auto it = creators.find(config.solver);
    if (it == creators.end() || !it->second) {
        throw std::invalid_argument("SolverFactory: no creator registered for solver '" +
                                    std::string(to_string(config.solver)) + "'");
    }
    return it->second(config);
}

void SolverFactory::register_creator(SolverKind kind, Creator creator) {
    if (!creator) throw std::invalid_argument("SolverFactory: creator must not be empty");
    registry()[kind] = std::move(creator);
}

bool SolverFactory::is_registered(SolverKind kind) {
    const Registry& creators = registry();
    const auto it = creators.find(kind);
    return it != creators.end() && static_cast<bool>(it->second);
}

std::vector<SolverKind> SolverFactory::registered_kinds() {
    const Registry& creators = registry();
    std::vector<SolverKind> kinds;
    kinds.reserve(creators.size());
    for (const auto& [kind, creator] : creators) {
        if (creator) kinds.push_back(kind);
    }
    return kinds;
}

}  // namespace maxwell
