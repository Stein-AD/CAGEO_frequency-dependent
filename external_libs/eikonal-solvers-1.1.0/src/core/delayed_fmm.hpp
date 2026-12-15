#pragma once

#include "compact_differences_diagnostics.hpp"

#include <eikonal/fmm_solver.hpp>

namespace eikonal::detail {

void solve_delayed_fd_2d(const Grid2D& grid, std::span<const float> input,
                         std::span<const PointSource2D> sources, std::span<float> times,
                         EikonalScheme scheme);
void solve_delayed_fd_3d(const Grid3D& grid, std::span<const float> input,
                         std::span<const PointSource3D> sources, std::span<float> times,
                         EikonalScheme scheme);
void solve_delayed_cd_2d(const Grid2D& grid, std::span<const float> input,
                         std::span<const PointSource2D> sources, std::span<float> times,
                         bool input_is_squared,
                         CompactDifferenceDiagnostics* diagnostics = nullptr);
void solve_delayed_cd_3d(const Grid3D& grid, std::span<const float> input,
                         std::span<const PointSource3D> sources, std::span<float> times,
                         bool input_is_squared);

} // namespace eikonal::detail
