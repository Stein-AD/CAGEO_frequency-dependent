#include <algorithm>
#include <eikonal/fmm_solver.hpp>
#include <ranges>
#include <stdexcept>
#include <vector>

namespace eikonal {

EikonalSolver::EikonalSolver(EikonalScheme scheme) {
    set_scheme(scheme);
}

void EikonalSolver::set_scheme(EikonalScheme scheme) {
    switch (scheme) {
    case EikonalScheme::finite_difference_first_order:
    case EikonalScheme::finite_difference_second_order:
    case EikonalScheme::compact_differences:
        scheme_ = scheme;
        return;
    }

    throw std::invalid_argument("Unknown EikonalScheme");
}

void EikonalSolver::solve_slowness(const Grid2D& grid, std::span<const float> slowness,
                                   std::span<const PointSource2D> sources,
                                   std::span<float> traveltime) {
    std::vector<float> slowness_squared(slowness.size());
    std::ranges::transform(slowness, slowness_squared.begin(),
                           [](float value) { return value * value; });
    solve(grid, slowness_squared, sources, traveltime);
}

void EikonalSolver::solve_slowness(const Grid3D& grid, std::span<const float> slowness,
                                   std::span<const PointSource3D> sources,
                                   std::span<float> traveltime) {
    std::vector<float> slowness_squared(slowness.size());
    std::ranges::transform(slowness, slowness_squared.begin(),
                           [](float value) { return value * value; });
    solve(grid, slowness_squared, sources, traveltime);
}

std::unique_ptr<EikonalSolver> make_eikonal_solver(EikonalSolverOptions options) {
    switch (options.kind) {
    case EikonalSolverKind::dirty_nasty:
        return std::make_unique<DirtyNastyFmm>(options.scheme);
    case EikonalSolverKind::strict:
        return std::make_unique<StrictFmm>(options.scheme);
    }

    throw std::invalid_argument("Unknown EikonalSolverKind");
}

} // namespace eikonal
