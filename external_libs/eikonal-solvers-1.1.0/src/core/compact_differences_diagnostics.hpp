#pragma once

#include <cstdint>
#include <eikonal/grid2d.hpp>
#include <eikonal/source.hpp>
#include <limits>
#include <span>

namespace eikonal::detail {

struct CompactDifferenceDiagnostics {
    std::uint64_t update_attempts = 0;
    std::uint64_t skipped_accepted = 0;
    std::uint64_t accepted_decrease_attempts = 0;
    std::uint64_t one_dimensional_updates = 0;
    std::uint64_t compact_updates = 0;
    std::uint64_t fallback_updates = 0;
    std::uint64_t fallback_missing_diagonal = 0;
    std::uint64_t fallback_diagonal_not_upwind = 0;
    std::uint64_t fallback_small_denominator = 0;
    std::uint64_t fallback_non_finite = 0;
    std::uint64_t fallback_non_causal = 0;
    std::uint64_t fallback_above_1d = 0;
    std::uint64_t sqrt_calls = 0;
    std::uint64_t accepted_nodes = 0;
    std::uint64_t acceptance_order_hash = 1469598103934665603ULL;
    float rho_min = std::numeric_limits<float>::infinity();
    float rho_max = -std::numeric_limits<float>::infinity();
    double rho_sum = 0.0;
};

void solve_dirty_nasty_compact_differences_2d_diagnostic(const Grid2D& grid,
                                                         std::span<const float> slowness_squared,
                                                         std::span<const PointSource2D> sources,
                                                         std::span<float> traveltime,
                                                         CompactDifferenceDiagnostics& diagnostics);

void solve_dirty_nasty_compact_differences_2d_slowness(const Grid2D& grid,
                                                       std::span<const float> slowness,
                                                       std::span<const PointSource2D> sources,
                                                       std::span<float> traveltime);

} // namespace eikonal::detail
