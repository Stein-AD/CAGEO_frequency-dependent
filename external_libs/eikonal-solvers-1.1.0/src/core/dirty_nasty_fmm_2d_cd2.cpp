#include "bucket_queue.hpp"
#include "bucket_scale.hpp"
#include "compact_differences_2d.hpp"
#include "compact_differences_diagnostics.hpp"
#include "delayed_fmm.hpp"
#include "source_initialization.hpp"

#include <algorithm>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <vector>

namespace eikonal {

namespace {

constexpr unsigned char kFarState = 0;
constexpr unsigned char kFrontState = 1;
constexpr unsigned char kAcceptedState = 2;

#if defined(__GNUC__) || defined(__clang__)
#define EIKONAL_ALWAYS_INLINE [[gnu::always_inline]] inline
#define EIKONAL_RESTRICT __restrict__
#else
#define EIKONAL_ALWAYS_INLINE inline
#define EIKONAL_RESTRICT
#endif

struct CompactGridMetrics2D {
    explicit CompactGridMetrics2D(const Grid2D& grid)
        : nx(grid.nx), nz(grid.nz), dx(grid.dx), dz(grid.dz), last_x_begin((grid.nx - 1) * grid.nz),
          inv_dx2(1.0F / (grid.dx * grid.dx)), inv_dz2(1.0F / (grid.dz * grid.dz)),
          compact_weight_sum(inv_dx2 + inv_dz2), compact_step_squared(grid.dx * grid.dx) {}

    int nx = 0;
    int nz = 0;
    float dx = 0.0F;
    float dz = 0.0F;
    int last_x_begin = 0;
    float inv_dx2 = 0.0F;
    float inv_dz2 = 0.0F;
    float compact_weight_sum = 0.0F;
    float compact_step_squared = 0.0F;
};

using CompactBucketQueue = detail::BucketQueue<false>;

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const CompactGridMetrics2D& metrics, int ix,
                                                     int iz) {
    return iz + (metrics.nz * ix);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE bool is_known(const unsigned char* EIKONAL_RESTRICT state,
                                                  int index) {
    return state[index] != kFarState;
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE bool is_accepted(const unsigned char* EIKONAL_RESTRICT state,
                                                     int index) {
    return state[index] == kAcceptedState;
}

template <class Queue>
EIKONAL_ALWAYS_INLINE void push_or_decrease(unsigned char* EIKONAL_RESTRICT state, Queue& heap,
                                            int index, float time) {
    if constexpr (!Queue::kSupportsDecrease) {
        if (state[index] == kFrontState) {
            return;
        }
    }
    state[index] = kFrontState;
    heap.push(time, index);
}

void validate_input(const Grid2D& grid, std::span<const float> input,
                    std::span<const PointSource2D> sources, std::span<float> traveltime) {
    if (grid.nx <= 0 || grid.nz <= 0 || grid.dx <= 0.0F || grid.dz <= 0.0F) {
        throw std::invalid_argument("Grid2D dimensions and spacing must be positive");
    }
    if (grid.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Grid2D size exceeds current FMM int index range");
    }
    if (input.size() != grid.size() || traveltime.size() != grid.size()) {
        throw std::invalid_argument("Input and traveltime spans must match Grid2D size");
    }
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

template <bool InputIsSquared, class Queue>
void initialize_sources(const Grid2D& grid, const CompactGridMetrics2D& metrics,
                        std::span<const float> input, std::span<const PointSource2D> sources,
                        std::span<unsigned char> state, std::span<float> traveltime, Queue& heap) {
    (void)metrics;
    std::ranges::fill(traveltime, std::numeric_limits<float>::infinity());
    const auto seeds = detail::build_source_seeds(grid, input, sources, InputIsSquared);
    for (const auto& seed : seeds) {
        traveltime[seed.index] = seed.time;
        state[seed.index] = Queue::kSupportsDecrease ? kFrontState : kAcceptedState;
        if (seed.boundary || Queue::kSupportsDecrease) {
            heap.push(seed.time, seed.index);
        }
    }
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float solve_single_stencil(float slowness_squared,
                                                               float stencil, float step) {
    return stencil + (std::sqrt(slowness_squared) * step);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
solve_two_stencils(float slowness_squared, float first_value, float first_stencil,
                   float first_weight, float first_step, float second_value, float second_stencil,
                   float second_weight, float second_step) {
    if (second_value < first_value) {
        std::swap(first_value, second_value);
        std::swap(first_stencil, second_stencil);
        std::swap(first_weight, second_weight);
        std::swap(first_step, second_step);
    }
    const float weight_sum = first_weight + second_weight;
    const float stencil_delta = second_stencil - first_stencil;
    const float discriminant = (weight_sum * slowness_squared) -
                               (first_weight * second_weight * stencil_delta * stencil_delta);
    if (discriminant >= 0.0F) {
        const float shifted_root =
            ((-first_weight * stencil_delta) + std::sqrt(discriminant)) / weight_sum;
        const float candidate = second_stencil + shifted_root;
        if (candidate > second_value) {
            return candidate;
        }
    }
    return solve_single_stencil(slowness_squared, first_stencil, first_step);
}

struct CompactAxisNeighbor {
    float time = std::numeric_limits<float>::infinity();
    float slowness = 0.0F;
    float step = 0.0F;
    int offset = 0;
};

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
compact_1d_candidate(float center_slowness, const CompactAxisNeighbor& neighbor) {
    return detail::compact_1d_candidate(neighbor.time, center_slowness, neighbor.slowness,
                                        neighbor.step);
}

template <bool UniformGrid, bool Instrument>
[[nodiscard]] EIKONAL_ALWAYS_INLINE float compact_difference_update(
    const CompactGridMetrics2D& metrics, const unsigned char* EIKONAL_RESTRICT state,
    const float* EIKONAL_RESTRICT slowness, const float* EIKONAL_RESTRICT traveltime, int center,
    int iz, detail::CompactDifferenceDiagnostics* diagnostics) {
    if constexpr (Instrument) {
        ++diagnostics->update_attempts;
    }
    CompactAxisNeighbor x_neighbor{.step = metrics.dx};
    CompactAxisNeighbor z_neighbor{.step = metrics.dz};
    if (center >= metrics.nz) {
        const int index = center - metrics.nz;
        if (is_known(state, index)) {
            x_neighbor = {.time = traveltime[index],
                          .slowness = slowness[index],
                          .step = metrics.dx,
                          .offset = -metrics.nz};
        }
    }
    if (center < metrics.last_x_begin) {
        const int index = center + metrics.nz;
        if (is_known(state, index) && traveltime[index] < x_neighbor.time) {
            x_neighbor = {.time = traveltime[index],
                          .slowness = slowness[index],
                          .step = metrics.dx,
                          .offset = metrics.nz};
        }
    }
    if (iz > 0) {
        const int index = center - 1;
        if (is_known(state, index)) {
            z_neighbor = {.time = traveltime[index],
                          .slowness = slowness[index],
                          .step = metrics.dz,
                          .offset = -1};
        }
    }
    if (iz + 1 < metrics.nz) {
        const int index = center + 1;
        if (is_known(state, index) && traveltime[index] < z_neighbor.time) {
            z_neighbor = {.time = traveltime[index],
                          .slowness = slowness[index],
                          .step = metrics.dz,
                          .offset = 1};
        }
    }

    const float center_slowness = slowness[center];
    if (x_neighbor.offset != 0 && z_neighbor.offset == 0) {
        if constexpr (Instrument) {
            ++diagnostics->one_dimensional_updates;
            ++diagnostics->sqrt_calls;
        }
        return compact_1d_candidate(center_slowness, x_neighbor);
    }
    if (z_neighbor.offset != 0 && x_neighbor.offset == 0) {
        if constexpr (Instrument) {
            ++diagnostics->one_dimensional_updates;
            ++diagnostics->sqrt_calls;
        }
        return compact_1d_candidate(center_slowness, z_neighbor);
    }
    if (x_neighbor.offset == 0) {
        return std::numeric_limits<float>::infinity();
    }

    const float x_candidate = compact_1d_candidate(center_slowness, x_neighbor);
    const float z_candidate = compact_1d_candidate(center_slowness, z_neighbor);
    if constexpr (Instrument) {
        diagnostics->sqrt_calls += 2;
    }
    if (x_candidate <= z_neighbor.time || z_candidate <= x_neighbor.time) {
        if constexpr (Instrument) {
            ++diagnostics->one_dimensional_updates;
        }
        if (x_candidate <= z_neighbor.time && z_candidate <= x_neighbor.time) {
            return std::min(x_candidate, z_candidate);
        }
        return x_candidate <= z_neighbor.time ? x_candidate : z_candidate;
    }

    const int diagonal = center + x_neighbor.offset + z_neighbor.offset;
    if (is_known(state, diagonal)) {
        detail::CompactCandidate2D candidate;
        if constexpr (UniformGrid) {
            candidate = detail::compact_2d_candidate_uniform<Instrument>(
                x_neighbor.time, x_neighbor.slowness, z_neighbor.time, z_neighbor.slowness,
                traveltime[diagonal], center_slowness, metrics.compact_step_squared, metrics.dx);
        } else {
            candidate = detail::compact_2d_candidate<Instrument>(
                x_neighbor.time, x_neighbor.slowness, z_neighbor.time, z_neighbor.slowness,
                traveltime[diagonal], center_slowness, metrics.inv_dx2, metrics.inv_dz2,
                metrics.compact_weight_sum, metrics.dx, metrics.dz);
        }
        if (candidate.status == detail::CompactCandidateStatus::accepted) {
            if (candidate.value <= std::min(x_candidate, z_candidate)) {
                if constexpr (Instrument) {
                    ++diagnostics->compact_updates;
                    diagnostics->rho_min = std::min(diagnostics->rho_min, candidate.rho);
                    diagnostics->rho_max = std::max(diagnostics->rho_max, candidate.rho);
                    diagnostics->rho_sum += candidate.rho;
                }
                return candidate.value;
            }
            if constexpr (Instrument) {
                ++diagnostics->fallback_above_1d;
            }
        } else if constexpr (Instrument) {
            switch (candidate.status) {
            case detail::CompactCandidateStatus::accepted:
                break;
            case detail::CompactCandidateStatus::diagonal_not_upwind:
                ++diagnostics->fallback_diagonal_not_upwind;
                break;
            case detail::CompactCandidateStatus::denominator_too_small:
                ++diagnostics->fallback_small_denominator;
                break;
            case detail::CompactCandidateStatus::non_finite:
                ++diagnostics->fallback_non_finite;
                break;
            case detail::CompactCandidateStatus::non_causal:
                ++diagnostics->fallback_non_causal;
                break;
            }
        }
    } else if constexpr (Instrument) {
        ++diagnostics->fallback_missing_diagonal;
    }
    if constexpr (Instrument) {
        ++diagnostics->fallback_updates;
    }
    return solve_two_stencils(center_slowness * center_slowness, x_neighbor.time, x_neighbor.time,
                              metrics.inv_dx2, metrics.dx, z_neighbor.time, z_neighbor.time,
                              metrics.inv_dz2, metrics.dz);
}

template <bool UniformGrid, bool Instrument, class Queue>
EIKONAL_ALWAYS_INLINE void
try_update(const CompactGridMetrics2D& metrics, unsigned char* EIKONAL_RESTRICT state,
           const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime, Queue& heap,
           int index, int iz, detail::CompactDifferenceDiagnostics* diagnostics) {
    if (is_accepted(state, index)) {
        if constexpr (Instrument) {
            ++diagnostics->skipped_accepted;
            const float candidate = compact_difference_update<UniformGrid, false>(
                metrics, state, slowness, traveltime, index, iz, nullptr);
            diagnostics->accepted_decrease_attempts += candidate < traveltime[index] ? 1U : 0U;
        }
        return;
    }
    const float candidate = compact_difference_update<UniformGrid, Instrument>(
        metrics, state, slowness, traveltime, index, iz, diagnostics);
    if (candidate < traveltime[index]) {
        traveltime[index] = candidate;
        push_or_decrease(state, heap, index, candidate);
    }
}

template <bool UniformGrid, bool Instrument, class Queue>
EIKONAL_ALWAYS_INLINE void
update_neighbors(const CompactGridMetrics2D& metrics, unsigned char* EIKONAL_RESTRICT state,
                 const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime,
                 Queue& heap, int index, int iz,
                 detail::CompactDifferenceDiagnostics* diagnostics) {
    if (index >= metrics.nz) {
        try_update<UniformGrid, Instrument>(metrics, state, slowness, traveltime, heap,
                                            index - metrics.nz, iz, diagnostics);
    }
    if (index < metrics.last_x_begin) {
        try_update<UniformGrid, Instrument>(metrics, state, slowness, traveltime, heap,
                                            index + metrics.nz, iz, diagnostics);
    }
    if (iz > 0) {
        try_update<UniformGrid, Instrument>(metrics, state, slowness, traveltime, heap, index - 1,
                                            iz - 1, diagnostics);
    }
    if (iz + 1 < metrics.nz) {
        try_update<UniformGrid, Instrument>(metrics, state, slowness, traveltime, heap, index + 1,
                                            iz + 1, diagnostics);
    }
}

template <bool UniformGrid, bool Instrument, class Queue>
void run_marching_loop(const CompactGridMetrics2D& metrics, unsigned char* EIKONAL_RESTRICT state,
                       const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime,
                       Queue& heap, detail::CompactDifferenceDiagnostics* diagnostics) {
    while (!heap.empty()) {
        const int index = heap.pop_min();
        state[index] = kAcceptedState;
        if constexpr (Instrument) {
            ++diagnostics->accepted_nodes;
            diagnostics->acceptance_order_hash ^=
                static_cast<std::uint64_t>(static_cast<unsigned int>(index));
            diagnostics->acceptance_order_hash *= 1099511628211ULL;
        }
        update_neighbors<UniformGrid, Instrument>(metrics, state, slowness, traveltime, heap, index,
                                                  index % metrics.nz, diagnostics);
    }
}

template <bool InputIsSquared, bool Instrument>
void solve_impl(const Grid2D& grid, std::span<const float> input,
                std::span<const PointSource2D> sources, std::span<float> traveltime,
                detail::CompactDifferenceDiagnostics* diagnostics) {
    const CompactGridMetrics2D metrics(grid);
    std::vector<unsigned char> state(grid.size(), kFarState);
    std::vector<float> owned_slowness;
    std::span<const float> slowness = input;
    if constexpr (InputIsSquared) {
        owned_slowness.resize(grid.size());
        std::ranges::transform(input, owned_slowness.begin(),
                               [](float value) { return std::sqrt(value); });
        slowness = owned_slowness;
    }
#ifdef EIKONAL_DELAYED_VARIANT
    using Queue = detail::BucketQueue<true>;
#else
    using Queue = CompactBucketQueue;
#endif
    Queue heap(grid.size());
    initialize_sources<InputIsSquared>(grid, metrics, input, sources, state, traveltime, heap);
    if (grid.dx == grid.dz) {
        run_marching_loop<true, Instrument>(metrics, state.data(), slowness.data(),
                                            traveltime.data(), heap, diagnostics);
    } else {
        run_marching_loop<false, Instrument>(metrics, state.data(), slowness.data(),
                                             traveltime.data(), heap, diagnostics);
    }
}

} // namespace

#ifdef EIKONAL_DELAYED_VARIANT
void detail::solve_delayed_cd_2d(const Grid2D& grid, std::span<const float> input,
                                 std::span<const PointSource2D> sources, std::span<float> times,
                                 bool input_is_squared, CompactDifferenceDiagnostics* diagnostics) {
#ifdef EIKONAL_ENABLE_COMPACT_DIAGNOSTICS
    if (diagnostics != nullptr) {
        solve_impl<true, true>(grid, input, sources, times, diagnostics);
        return;
    }
#endif
    if (input_is_squared) {
        solve_impl<true, false>(grid, input, sources, times, nullptr);
    } else {
        solve_impl<false, false>(grid, input, sources, times, nullptr);
    }
}
#else

void DirtyNastyFmm::solve_compact_differences(const Grid2D& grid,
                                              std::span<const float> slowness_squared,
                                              std::span<const PointSource2D> sources,
                                              std::span<float> traveltime) {
    solve_impl<true, false>(grid, slowness_squared, sources, traveltime, nullptr);
}

void detail::solve_dirty_nasty_compact_differences_2d_diagnostic(
    const Grid2D& grid, std::span<const float> slowness_squared,
    std::span<const PointSource2D> sources, std::span<float> traveltime,
    CompactDifferenceDiagnostics& diagnostics) {
    validate_input(grid, slowness_squared, sources, traveltime);
    diagnostics = {};
    if (detail::has_different_source_times(sources)) {
        detail::solve_delayed_cd_2d(grid, slowness_squared, sources, traveltime, true,
                                    &diagnostics);
        return;
    }
#ifdef EIKONAL_ENABLE_COMPACT_DIAGNOSTICS
    solve_impl<true, true>(grid, slowness_squared, sources, traveltime, &diagnostics);
#else
    solve_impl<true, false>(grid, slowness_squared, sources, traveltime, nullptr);
#endif
}

void detail::solve_dirty_nasty_compact_differences_2d_slowness(
    const Grid2D& grid, std::span<const float> slowness, std::span<const PointSource2D> sources,
    std::span<float> traveltime) {
    validate_input(grid, slowness, sources, traveltime);
    solve_impl<false, false>(grid, slowness, sources, traveltime, nullptr);
}

#endif

#undef EIKONAL_ALWAYS_INLINE
#undef EIKONAL_RESTRICT

} // namespace eikonal
