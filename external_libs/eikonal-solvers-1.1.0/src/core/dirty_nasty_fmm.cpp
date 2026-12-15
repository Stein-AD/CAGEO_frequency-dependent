#include "bucket_scale.hpp"
#include "compact_differences_diagnostics.hpp"
#include "delayed_fmm.hpp"
#include "source_initialization.hpp"

#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <limits>
#include <stdexcept>
#include <vector>

namespace eikonal {

namespace {

void validate_grid(const Grid2D& grid) {
    if (grid.nx <= 0 || grid.nz <= 0) {
        throw std::invalid_argument("Grid2D dimensions must be positive");
    }
    if (grid.dx <= 0.0F || grid.dz <= 0.0F) {
        throw std::invalid_argument("Grid2D spacing must be positive");
    }
    if (grid.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Grid2D size exceeds current FMM int index range");
    }
}

void validate_grid(const Grid3D& grid) {
    if (grid.nx <= 0 || grid.ny <= 0 || grid.nz <= 0) {
        throw std::invalid_argument("Grid3D dimensions must be positive");
    }
    if (grid.dx <= 0.0F || grid.dy <= 0.0F || grid.dz <= 0.0F) {
        throw std::invalid_argument("Grid3D spacing must be positive");
    }
    if (grid.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Grid3D size exceeds current FMM int index range");
    }
}

void validate_spans(const Grid2D& grid, std::span<const float> slowness_squared,
                    std::span<float> traveltime) {
    if (slowness_squared.size() != grid.size()) {
        throw std::invalid_argument("Slowness squared span size does not match Grid2D size");
    }
    if (traveltime.size() != grid.size()) {
        throw std::invalid_argument("Traveltime span size does not match Grid2D size");
    }
}

void validate_spans(const Grid3D& grid, std::span<const float> slowness_squared,
                    std::span<float> traveltime) {
    if (slowness_squared.size() != grid.size()) {
        throw std::invalid_argument("Slowness squared span size does not match Grid3D size");
    }
    if (traveltime.size() != grid.size()) {
        throw std::invalid_argument("Traveltime span size does not match Grid3D size");
    }
}

void validate_sources(const Grid2D& grid, std::span<const PointSource2D> sources) {
    if (sources.empty()) {
        throw std::invalid_argument("Point source set must not be empty");
    }

    const float xmax = grid.x0 + (static_cast<float>(grid.nx - 1) * grid.dx);
    const float zmax = grid.z0 + (static_cast<float>(grid.nz - 1) * grid.dz);
    for (const PointSource2D& source : sources) {
        if (!(source.time >= 0.0F) || !std::isfinite(source.time) || !std::isfinite(source.x) ||
            !std::isfinite(source.z)) {
            throw std::invalid_argument("Source coordinates and nonnegative time must be finite");
        }
        if (source.x < grid.x0 || source.x > xmax || source.z < grid.z0 || source.z > zmax) {
            throw std::invalid_argument("Point source is outside Grid2D");
        }
    }
}

void validate_sources(const Grid3D& grid, std::span<const PointSource3D> sources) {
    if (sources.empty()) {
        throw std::invalid_argument("Point source set must not be empty");
    }

    const float xmax = grid.x0 + (static_cast<float>(grid.nx - 1) * grid.dx);
    const float ymax = grid.y0 + (static_cast<float>(grid.ny - 1) * grid.dy);
    const float zmax = grid.z0 + (static_cast<float>(grid.nz - 1) * grid.dz);
    for (const PointSource3D& source : sources) {
        if (!(source.time >= 0.0F) || !std::isfinite(source.time) || !std::isfinite(source.x) ||
            !std::isfinite(source.z) || !std::isfinite(source.y)) {
            throw std::invalid_argument("Source coordinates and nonnegative time must be finite");
        }
        if (source.x < grid.x0 || source.x > xmax || source.y < grid.y0 || source.y > ymax ||
            source.z < grid.z0 || source.z > zmax) {
            throw std::invalid_argument("Point source is outside Grid3D");
        }
    }
}

[[nodiscard]] Grid2D make_2d_grid_from_flat_3d(const Grid3D& grid) {
    if (grid.nx == 1) {
        return {.nx = grid.ny,
                .nz = grid.nz,
                .dx = grid.dy,
                .dz = grid.dz,
                .x0 = grid.y0,
                .z0 = grid.z0};
    }
    if (grid.ny == 1) {
        return {.nx = grid.nx,
                .nz = grid.nz,
                .dx = grid.dx,
                .dz = grid.dz,
                .x0 = grid.x0,
                .z0 = grid.z0};
    }
    return {
        .nx = grid.nx, .nz = grid.ny, .dx = grid.dx, .dz = grid.dy, .x0 = grid.x0, .z0 = grid.y0};
}

[[nodiscard]] std::vector<PointSource2D>
make_2d_sources_from_flat_3d(const Grid3D& grid, std::span<const PointSource3D> sources) {
    std::vector<PointSource2D> result;
    result.reserve(sources.size());
    for (const PointSource3D& source : sources) {
        if (grid.nx == 1) {
            result.push_back({.x = source.y, .z = source.z, .time = source.time});
        } else if (grid.ny == 1) {
            result.push_back({.x = source.x, .z = source.z, .time = source.time});
        } else {
            result.push_back({.x = source.x, .z = source.y, .time = source.time});
        }
    }
    return result;
}

} // namespace

void DirtyNastyFmm::solve(const Grid2D& grid, std::span<const float> slowness_squared,
                          std::span<const PointSource2D> sources, std::span<float> traveltime) {
    validate_grid(grid);
    validate_spans(grid, slowness_squared, traveltime);
    validate_sources(grid, sources);
    detail::validate_bucket_scale<true>(grid, slowness_squared, sources);
    if (detail::has_different_source_times(sources)) {
        if (scheme() == EikonalScheme::compact_differences) {
            detail::solve_delayed_cd_2d(grid, slowness_squared, sources, traveltime, true);
        } else {
            detail::solve_delayed_fd_2d(grid, slowness_squared, sources, traveltime, scheme());
        }
        return;
    }

    if (scheme() == EikonalScheme::finite_difference_first_order) {
        solve_first_order(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::finite_difference_second_order) {
        solve_second_order(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::compact_differences) {
        solve_compact_differences(grid, slowness_squared, sources, traveltime);
        return;
    }

    throw std::logic_error("Unsupported eikonal scheme");
}

void DirtyNastyFmm::solve(const Grid3D& grid, std::span<const float> slowness_squared,
                          std::span<const PointSource3D> sources, std::span<float> traveltime) {
    validate_grid(grid);
    validate_spans(grid, slowness_squared, traveltime);
    validate_sources(grid, sources);

    if (grid.nx == 1 || grid.ny == 1 || grid.nz == 1) {
        const Grid2D flat_grid = make_2d_grid_from_flat_3d(grid);
        const std::vector<PointSource2D> flat_sources = make_2d_sources_from_flat_3d(grid, sources);
        solve(flat_grid, slowness_squared, flat_sources, traveltime);
        return;
    }

    detail::validate_bucket_scale<true>(grid, slowness_squared, sources);
    if (detail::has_different_source_times(sources)) {
        if (scheme() == EikonalScheme::compact_differences) {
            detail::solve_delayed_cd_3d(grid, slowness_squared, sources, traveltime, true);
        } else {
            detail::solve_delayed_fd_3d(grid, slowness_squared, sources, traveltime, scheme());
        }
        return;
    }

    if (scheme() == EikonalScheme::compact_differences) {
        solve_compact_differences_3d(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::finite_difference_first_order) {
        solve_first_order_3d(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::finite_difference_second_order) {
        solve_second_order_3d(grid, slowness_squared, sources, traveltime);
        return;
    }

    throw std::logic_error("Unsupported eikonal scheme");
}

void DirtyNastyFmm::solve_slowness(const Grid2D& grid, std::span<const float> slowness,
                                   std::span<const PointSource2D> sources,
                                   std::span<float> traveltime) {
    if (scheme() == EikonalScheme::compact_differences) {
        validate_grid(grid);
        validate_spans(grid, slowness, traveltime);
        validate_sources(grid, sources);
        detail::validate_bucket_scale<false>(grid, slowness, sources);
        if (detail::has_different_source_times(sources)) {
            detail::solve_delayed_cd_2d(grid, slowness, sources, traveltime, false);
            return;
        }
        detail::solve_dirty_nasty_compact_differences_2d_slowness(grid, slowness, sources,
                                                                  traveltime);
        return;
    }
    EikonalSolver::solve_slowness(grid, slowness, sources, traveltime);
}

void DirtyNastyFmm::solve_slowness(const Grid3D& grid, std::span<const float> slowness,
                                   std::span<const PointSource3D> sources,
                                   std::span<float> traveltime) {
    validate_grid(grid);
    validate_spans(grid, slowness, traveltime);
    validate_sources(grid, sources);

    if (grid.nx == 1 || grid.ny == 1 || grid.nz == 1) {
        const Grid2D flat_grid = make_2d_grid_from_flat_3d(grid);
        const std::vector<PointSource2D> flat_sources = make_2d_sources_from_flat_3d(grid, sources);
        solve_slowness(flat_grid, slowness, flat_sources, traveltime);
        return;
    }

    if (scheme() == EikonalScheme::compact_differences) {
        detail::validate_bucket_scale<false>(grid, slowness, sources);
        if (detail::has_different_source_times(sources)) {
            detail::solve_delayed_cd_3d(grid, slowness, sources, traveltime, false);
            return;
        }
        solve_compact_differences_3d_slowness(grid, slowness, sources, traveltime);
        return;
    }

    EikonalSolver::solve_slowness(grid, slowness, sources, traveltime);
}

} // namespace eikonal
