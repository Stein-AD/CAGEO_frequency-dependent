#include "bucket_queue.hpp"
#include "bucket_scale.hpp"
#include "compact_differences_2d.hpp"
#include "compact_differences_3d.hpp"
#include "delayed_fmm.hpp"
#include "source_initialization.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <limits>
#include <ranges>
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

struct CompactGridMetrics3D {
    explicit CompactGridMetrics3D(const Grid3D& grid)
        : nx(grid.nx), ny(grid.ny), nz(grid.nz), dx(grid.dx), dy(grid.dy), dz(grid.dz),
          stride_y(grid.nz), stride_x(grid.nz * grid.ny), inv_dx2(1.0F / (grid.dx * grid.dx)),
          inv_dy2(1.0F / (grid.dy * grid.dy)), inv_dz2(1.0F / (grid.dz * grid.dz)),
          step_squared(grid.dx * grid.dx) {}

    int nx = 0;
    int ny = 0;
    int nz = 0;
    float dx = 0.0F;
    float dy = 0.0F;
    float dz = 0.0F;
    int stride_z = 1;
    int stride_y = 0;
    int stride_x = 0;
    float inv_dx2 = 0.0F;
    float inv_dy2 = 0.0F;
    float inv_dz2 = 0.0F;
    float step_squared = 0.0F;
};

using CompactBucketQueue3D = detail::BucketQueue<false>;

struct CompactAxisNeighbor3D {
    float time = std::numeric_limits<float>::infinity();
    float slowness = 0.0F;
    float step = 0.0F;
    float inv_step2 = 0.0F;
    int offset = 0;
};

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const CompactGridMetrics3D& metrics, int ix,
                                                     int iy, int iz) {
    return iz + (metrics.nz * (iy + (metrics.ny * ix)));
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

template <bool InputIsSquared, class Queue>
void initialize_sources(const Grid3D& grid, const CompactGridMetrics3D& metrics,
                        std::span<const float> input, std::span<const PointSource3D> sources,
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
solve_two_stencils(float slowness_squared, float first_value, float first_weight, float first_step,
                   float second_value, float second_weight, float second_step) {
    if (second_value < first_value) {
        std::swap(first_value, second_value);
        std::swap(first_weight, second_weight);
        std::swap(first_step, second_step);
    }
    const float weight_sum = first_weight + second_weight;
    const float stencil_delta = second_value - first_value;
    const float discriminant = (weight_sum * slowness_squared) -
                               (first_weight * second_weight * stencil_delta * stencil_delta);
    if (discriminant >= 0.0F) {
        const float shifted_root =
            ((-first_weight * stencil_delta) + std::sqrt(discriminant)) / weight_sum;
        const float candidate = second_value + shifted_root;
        if (candidate > second_value) {
            return candidate;
        }
    }
    return solve_single_stencil(slowness_squared, first_value, first_step);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float solve_three_stencils(float slowness_squared,
                                                               const CompactAxisNeighbor3D& first,
                                                               const CompactAxisNeighbor3D& second,
                                                               const CompactAxisNeighbor3D& third) {
    const float weight_sum = first.inv_step2 + second.inv_step2 + third.inv_step2;
    const float weighted_mean = ((first.time * first.inv_step2) + (second.time * second.inv_step2) +
                                 (third.time * third.inv_step2)) /
                                weight_sum;
    const float weighted_square_sum = (first.time * first.time * first.inv_step2) +
                                      (second.time * second.time * second.inv_step2) +
                                      (third.time * third.time * third.inv_step2);
    const float discriminant =
        (weighted_mean * weighted_mean) + ((slowness_squared - weighted_square_sum) / weight_sum);
    if (discriminant >= 0.0F) {
        const float candidate = weighted_mean + std::sqrt(discriminant);
        if (candidate > third.time) {
            return candidate;
        }
    }
    return solve_two_stencils(slowness_squared, first.time, first.inv_step2, first.step,
                              second.time, second.inv_step2, second.step);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE CompactAxisNeighbor3D select_axis_neighbor(
    const unsigned char* EIKONAL_RESTRICT state, const float* EIKONAL_RESTRICT slowness,
    const float* EIKONAL_RESTRICT traveltime, int center, int coordinate, int samples, int stride,
    float step, float inv_step2) {
    CompactAxisNeighbor3D result{.step = step, .inv_step2 = inv_step2};
    if (coordinate > 0) {
        const int index = center - stride;
        if (is_known(state, index)) {
            result = {.time = traveltime[index],
                      .slowness = slowness[index],
                      .step = step,
                      .inv_step2 = inv_step2,
                      .offset = -stride};
        }
    }
    if (coordinate + 1 < samples) {
        const int index = center + stride;
        if (is_known(state, index) && traveltime[index] < result.time) {
            result = {.time = traveltime[index],
                      .slowness = slowness[index],
                      .step = step,
                      .inv_step2 = inv_step2,
                      .offset = stride};
        }
    }
    return result;
}

EIKONAL_ALWAYS_INLINE void
sort_axis_neighbors(std::array<const CompactAxisNeighbor3D*, 3>& neighbors) {
    if (neighbors[1]->time < neighbors[0]->time) {
        std::swap(neighbors[0], neighbors[1]);
    }
    if (neighbors[2]->time < neighbors[1]->time) {
        std::swap(neighbors[1], neighbors[2]);
    }
    if (neighbors[1]->time < neighbors[0]->time) {
        std::swap(neighbors[0], neighbors[1]);
    }
}

template <bool UniformGrid>
[[nodiscard]] EIKONAL_ALWAYS_INLINE float compact_difference_update(
    const CompactGridMetrics3D& metrics, const unsigned char* EIKONAL_RESTRICT state,
    const float* EIKONAL_RESTRICT slowness, const float* EIKONAL_RESTRICT traveltime, int center,
    int ix, int iy, int iz) {
    const std::array<CompactAxisNeighbor3D, 3> axis_neighbors{
        select_axis_neighbor(state, slowness, traveltime, center, ix, metrics.nx, metrics.stride_x,
                             metrics.dx, metrics.inv_dx2),
        select_axis_neighbor(state, slowness, traveltime, center, iy, metrics.ny, metrics.stride_y,
                             metrics.dy, metrics.inv_dy2),
        select_axis_neighbor(state, slowness, traveltime, center, iz, metrics.nz, metrics.stride_z,
                             metrics.dz, metrics.inv_dz2),
    };
    std::array<const CompactAxisNeighbor3D*, 3> neighbors{axis_neighbors.data(), &axis_neighbors[1],
                                                          &axis_neighbors[2]};
    sort_axis_neighbors(neighbors);
    const CompactAxisNeighbor3D& first = *neighbors[0];
    const CompactAxisNeighbor3D& second = *neighbors[1];
    const CompactAxisNeighbor3D& third = *neighbors[2];
    if (first.offset == 0) {
        return std::numeric_limits<float>::infinity();
    }

    const float center_slowness = slowness[center];
    const float first_1d =
        detail::compact_1d_candidate(first.time, center_slowness, first.slowness, first.step);
    if (second.offset == 0 || first_1d <= second.time) {
        return first_1d;
    }

    const float second_1d =
        detail::compact_1d_candidate(second.time, center_slowness, second.slowness, second.step);
    const float slowness_squared = center_slowness * center_slowness;
    float two_dimensional = std::numeric_limits<float>::infinity();
    const int first_second_diagonal = center + first.offset + second.offset;
    if (is_known(state, first_second_diagonal)) {
        const detail::CompactCandidate2D compact_two = detail::compact_2d_candidate(
            first.time, first.slowness, second.time, second.slowness,
            traveltime[first_second_diagonal], center_slowness, first.inv_step2, second.inv_step2,
            first.inv_step2 + second.inv_step2, first.step, second.step);
        if (compact_two.status == detail::CompactCandidateStatus::accepted &&
            compact_two.value <= std::min(first_1d, second_1d)) {
            two_dimensional = compact_two.value;
        }
    }
    if (!std::isfinite(two_dimensional)) {
        two_dimensional =
            solve_two_stencils(slowness_squared, first.time, first.inv_step2, first.step,
                               second.time, second.inv_step2, second.step);
    }

    if (third.offset == 0 || two_dimensional <= third.time) {
        return two_dimensional;
    }

    const int first_third_diagonal = center + first.offset + third.offset;
    const int second_third_diagonal = center + second.offset + third.offset;
    const int corner = center + first.offset + second.offset + third.offset;
    if (is_known(state, first_second_diagonal) && is_known(state, first_third_diagonal) &&
        is_known(state, second_third_diagonal) && is_known(state, corner)) {
        detail::CompactCandidate3D compact_three;
        if constexpr (UniformGrid) {
            compact_three = detail::compact_3d_candidate_uniform(
                first.time, first.slowness, second.time, second.slowness, third.time,
                third.slowness, traveltime[first_second_diagonal], traveltime[first_third_diagonal],
                traveltime[second_third_diagonal], traveltime[corner], center_slowness,
                metrics.step_squared);
        } else {
            compact_three = detail::compact_3d_candidate(
                first.time, first.slowness, second.time, second.slowness, third.time,
                third.slowness, traveltime[first_second_diagonal], traveltime[first_third_diagonal],
                traveltime[second_third_diagonal], traveltime[corner], center_slowness,
                first.inv_step2, second.inv_step2, third.inv_step2);
        }
        if (compact_three.status == detail::CompactCandidateStatus::accepted) {
            const float third_1d = detail::compact_1d_candidate(third.time, center_slowness,
                                                                third.slowness, third.step);
            if (compact_three.value <= std::min({first_1d, second_1d, third_1d})) {
                return compact_three.value;
            }
        }
    }

    return solve_three_stencils(slowness_squared, first, second, third);
}

template <bool UniformGrid, class Queue>
EIKONAL_ALWAYS_INLINE void
try_update(const CompactGridMetrics3D& metrics, unsigned char* EIKONAL_RESTRICT state,
           const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime, Queue& heap,
           int index, int ix, int iy, int iz) {
    if (is_accepted(state, index)) {
        return;
    }
    const float candidate = compact_difference_update<UniformGrid>(metrics, state, slowness,
                                                                   traveltime, index, ix, iy, iz);
    if (candidate < traveltime[index]) {
        traveltime[index] = candidate;
        push_or_decrease(state, heap, index, candidate);
    }
}

template <bool UniformGrid, class Queue>
EIKONAL_ALWAYS_INLINE void
update_neighbors(const CompactGridMetrics3D& metrics, unsigned char* EIKONAL_RESTRICT state,
                 const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime,
                 Queue& heap, int index, int ix, int iy, int iz) {
    if (ix > 0) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index - metrics.stride_x, ix - 1, iy, iz);
    }
    if (ix + 1 < metrics.nx) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index + metrics.stride_x, ix + 1, iy, iz);
    }
    if (iy > 0) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index - metrics.stride_y, ix, iy - 1, iz);
    }
    if (iy + 1 < metrics.ny) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index + metrics.stride_y, ix, iy + 1, iz);
    }
    if (iz > 0) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index - metrics.stride_z, ix, iy, iz - 1);
    }
    if (iz + 1 < metrics.nz) {
        try_update<UniformGrid>(metrics, state, slowness, traveltime, heap,
                                index + metrics.stride_z, ix, iy, iz + 1);
    }
}

template <bool UniformGrid, class Queue>
void run_marching_loop(const CompactGridMetrics3D& metrics, unsigned char* EIKONAL_RESTRICT state,
                       const float* EIKONAL_RESTRICT slowness, float* EIKONAL_RESTRICT traveltime,
                       Queue& heap) {
    while (!heap.empty()) {
        const int index = heap.pop_min();
        state[index] = kAcceptedState;
        const int ix = index / metrics.stride_x;
        const int remainder = index - (ix * metrics.stride_x);
        const int iy = remainder / metrics.stride_y;
        const int iz = remainder - (iy * metrics.stride_y);
        update_neighbors<UniformGrid>(metrics, state, slowness, traveltime, heap, index, ix, iy,
                                      iz);
    }
}

template <bool InputIsSquared>
void solve_impl(const Grid3D& grid, std::span<const float> input,
                std::span<const PointSource3D> sources, std::span<float> traveltime) {
    const CompactGridMetrics3D metrics(grid);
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
    using Queue = CompactBucketQueue3D;
#endif
    Queue heap(grid.size());
    initialize_sources<InputIsSquared>(grid, metrics, input, sources, state, traveltime, heap);
    if (grid.dx == grid.dy && grid.dy == grid.dz) {
        run_marching_loop<true>(metrics, state.data(), slowness.data(), traveltime.data(), heap);
    } else {
        run_marching_loop<false>(metrics, state.data(), slowness.data(), traveltime.data(), heap);
    }
}

} // namespace

#ifdef EIKONAL_DELAYED_VARIANT
void detail::solve_delayed_cd_3d(const Grid3D& grid, std::span<const float> input,
                                 std::span<const PointSource3D> sources, std::span<float> times,
                                 bool input_is_squared) {
    if (input_is_squared) {
        solve_impl<true>(grid, input, sources, times);
    } else {
        solve_impl<false>(grid, input, sources, times);
    }
}
#else

void DirtyNastyFmm::solve_compact_differences_3d(const Grid3D& grid,
                                                 std::span<const float> slowness_squared,
                                                 std::span<const PointSource3D> sources,
                                                 std::span<float> traveltime) {
    solve_impl<true>(grid, slowness_squared, sources, traveltime);
}

void DirtyNastyFmm::solve_compact_differences_3d_slowness(const Grid3D& grid,
                                                          std::span<const float> slowness,
                                                          std::span<const PointSource3D> sources,
                                                          std::span<float> traveltime) {
    solve_impl<false>(grid, slowness, sources, traveltime);
}

#endif

#undef EIKONAL_ALWAYS_INLINE
#undef EIKONAL_RESTRICT

} // namespace eikonal
