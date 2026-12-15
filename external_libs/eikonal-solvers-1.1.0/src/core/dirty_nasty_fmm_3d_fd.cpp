#include "bucket_queue.hpp"
#include "bucket_scale.hpp"
#include "delayed_fmm.hpp"
#include "source_initialization.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <limits>
#include <vector>

namespace eikonal {

namespace {

constexpr unsigned char kFarState = 0;
constexpr unsigned char kFrontState = 1;
constexpr unsigned char kAcceptedState = 2;
// Bucket queue quantization: 10000 keys per second, i.e. 100 us per bucket.

#if defined(__GNUC__) || defined(__clang__)
#define EIKONAL_ALWAYS_INLINE [[gnu::always_inline]] inline
#define EIKONAL_NOINLINE [[gnu::noinline]]
#define EIKONAL_RESTRICT __restrict__
#else
#define EIKONAL_ALWAYS_INLINE inline
#define EIKONAL_NOINLINE
#define EIKONAL_RESTRICT
#endif

// NOLINTBEGIN(cppcoreguidelines-prefer-member-initializer)
struct GridMetrics3D {
    explicit GridMetrics3D(const Grid3D& grid)
        : nx(grid.nx), ny(grid.ny), nz(grid.nz), dx(grid.dx), dy(grid.dy), dz(grid.dz),
          stride_y(grid.nz), stride_x(grid.nz * grid.ny) {
        inv_dx2 = 1.0F / (grid.dx * grid.dx);
        inv_dy2 = 1.0F / (grid.dy * grid.dy);
        inv_dz2 = 1.0F / (grid.dz * grid.dz);
        second_order_inv_dx2 = 2.25F * inv_dx2;
        second_order_inv_dy2 = 2.25F * inv_dy2;
        second_order_inv_dz2 = 2.25F * inv_dz2;
        second_order_dx_step = grid.dx / 1.5F;
        second_order_dy_step = grid.dy / 1.5F;
        second_order_dz_step = grid.dz / 1.5F;
    }

    int nx;
    int ny;
    int nz;
    float dx;
    float dy;
    float dz;
    int stride_z = 1;
    int stride_y;
    int stride_x;
    float inv_dx2 = 0.0F;
    float inv_dy2 = 0.0F;
    float inv_dz2 = 0.0F;
    float second_order_inv_dx2 = 0.0F;
    float second_order_inv_dy2 = 0.0F;
    float second_order_inv_dz2 = 0.0F;
    float second_order_dx_step = 0.0F;
    float second_order_dy_step = 0.0F;
    float second_order_dz_step = 0.0F;
};
// NOLINTEND(cppcoreguidelines-prefer-member-initializer)

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const GridMetrics3D& metrics, int ix, int iy,
                                                     int iz) {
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

using BucketQueue = detail::BucketQueue<false>;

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

template <class Queue>
void initialize_sources(const Grid3D& grid, const GridMetrics3D& metrics,
                        std::span<const float> slowness_squared,
                        std::span<const PointSource3D> sources, std::span<unsigned char> state,
                        std::span<float> traveltime, Queue& heap) {
    (void)metrics;
    std::ranges::fill(traveltime, std::numeric_limits<float>::infinity());
    const auto seeds = detail::build_source_seeds(grid, slowness_squared, sources, true);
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

struct Stencil3D {
    float value = std::numeric_limits<float>::infinity();
    float stencil = std::numeric_limits<float>::infinity();
    float weight = 0.0F;
    float step = 0.0F;
    bool has_value = false;
};

EIKONAL_ALWAYS_INLINE void sort_stencils(std::array<const Stencil3D*, 3>& stencils) {
    if (stencils[1]->value < stencils[0]->value) {
        std::swap(stencils[0], stencils[1]);
    }
    if (stencils[2]->value < stencils[1]->value) {
        std::swap(stencils[1], stencils[2]);
    }
    if (stencils[1]->value < stencils[0]->value) {
        std::swap(stencils[0], stencils[1]);
    }
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float solve_three_stencils(float slowness_squared,
                                                               const Stencil3D& first,
                                                               const Stencil3D& second,
                                                               const Stencil3D& third) {
    const float weight_sum = first.weight + second.weight + third.weight;
    const float weighted_mean = ((first.stencil * first.weight) + (second.stencil * second.weight) +
                                 (third.stencil * third.weight)) /
                                weight_sum;
    const float weighted_square_sum = (first.stencil * first.stencil * first.weight) +
                                      (second.stencil * second.stencil * second.weight) +
                                      (third.stencil * third.stencil * third.weight);
    const float discriminant =
        (weighted_mean * weighted_mean) + ((slowness_squared - weighted_square_sum) / weight_sum);

    if (discriminant >= 0.0F) {
        const float candidate = weighted_mean + std::sqrt(discriminant);
        if (candidate > third.value) {
            return candidate;
        }
    }

    return solve_two_stencils(slowness_squared, first.value, first.stencil, first.weight,
                              first.step, second.value, second.stencil, second.weight, second.step);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE Stencil3D make_axis_stencil(
    const unsigned char* EIKONAL_RESTRICT state, const float* EIKONAL_RESTRICT traveltime,
    int center, int coordinate, int samples, int stride, float inv_step2, float step,
    float second_order_inv_step2, float second_order_step, bool use_second_order) {
    Stencil3D result;
    float lower = 0.0F;
    float upper = 0.0F;
    bool has_lower = false;
    bool has_upper = false;

    if (coordinate > 0) {
        const int index = center - stride;
        if (is_known(state, index)) {
            lower = traveltime[index];
            has_lower = true;
        }
    }
    if (coordinate + 1 < samples) {
        const int index = center + stride;
        if (is_known(state, index)) {
            upper = traveltime[index];
            has_upper = true;
        }
    }

    if (!has_lower && !has_upper) {
        return result;
    }

    const bool use_lower = has_lower && (!has_upper || lower <= upper);
    const float near_time = use_lower ? lower : upper;
    result.value = near_time;
    result.stencil = near_time;
    result.weight = inv_step2;
    result.step = step;
    result.has_value = true;

    if (!use_second_order) {
        return result;
    }

    bool has_far_time = false;
    float far_time = 0.0F;
    if (use_lower && coordinate > 1) {
        const int index = center - (2 * stride);
        if (is_known(state, index)) {
            far_time = traveltime[index];
            has_far_time = true;
        }
    } else if (!use_lower && coordinate + 2 < samples) {
        const int index = center + (2 * stride);
        if (is_known(state, index)) {
            far_time = traveltime[index];
            has_far_time = true;
        }
    }

    if (has_far_time && near_time >= far_time) {
        result.stencil = ((4.0F * near_time) - far_time) / 3.0F;
        result.weight = second_order_inv_step2;
        result.step = second_order_step;
    }

    return result;
}

template <int Order>
[[nodiscard]] EIKONAL_ALWAYS_INLINE float
update_3d(const GridMetrics3D& metrics, const unsigned char* EIKONAL_RESTRICT state,
          const float* EIKONAL_RESTRICT slowness_squared, const float* EIKONAL_RESTRICT traveltime,
          int center, int ix, int iy, int iz) {
    const std::array<Stencil3D, 3> axis_stencils{
        make_axis_stencil(state, traveltime, center, ix, metrics.nx, metrics.stride_x,
                          metrics.inv_dx2, metrics.dx, metrics.second_order_inv_dx2,
                          metrics.second_order_dx_step, Order == 2),
        make_axis_stencil(state, traveltime, center, iy, metrics.ny, metrics.stride_y,
                          metrics.inv_dy2, metrics.dy, metrics.second_order_inv_dy2,
                          metrics.second_order_dy_step, Order == 2),
        make_axis_stencil(state, traveltime, center, iz, metrics.nz, metrics.stride_z,
                          metrics.inv_dz2, metrics.dz, metrics.second_order_inv_dz2,
                          metrics.second_order_dz_step, Order == 2),
    };
    std::array<const Stencil3D*, 3> stencils{axis_stencils.data(), &axis_stencils[1],
                                             &axis_stencils[2]};
    sort_stencils(stencils);
    const Stencil3D& first = *stencils[0];
    const Stencil3D& second = *stencils[1];
    const Stencil3D& third = *stencils[2];

    const float slowness2 = slowness_squared[center];
    if (third.has_value) {
        return solve_three_stencils(slowness2, first, second, third);
    }
    if (second.has_value) {
        return solve_two_stencils(slowness2, first.value, first.stencil, first.weight, first.step,
                                  second.value, second.stencil, second.weight, second.step);
    }
    if (first.has_value) {
        return solve_single_stencil(slowness2, first.stencil, first.step);
    }

    return std::numeric_limits<float>::infinity();
}

template <int Order, class Queue>
EIKONAL_ALWAYS_INLINE void
try_update_3d(const GridMetrics3D& metrics, unsigned char* EIKONAL_RESTRICT state,
              const float* EIKONAL_RESTRICT slowness_squared, float* EIKONAL_RESTRICT traveltime,
              Queue& heap, int index, int ix, int iy, int iz) {
    if (is_accepted(state, index)) {
        return;
    }

    const float candidate =
        update_3d<Order>(metrics, state, slowness_squared, traveltime, index, ix, iy, iz);
    if (candidate < traveltime[index]) {
        traveltime[index] = candidate;
        push_or_decrease(state, heap, index, candidate);
    }
}

template <int Order, class Queue>
EIKONAL_ALWAYS_INLINE void update_neighbors_3d(const GridMetrics3D& metrics,
                                               unsigned char* EIKONAL_RESTRICT state,
                                               const float* EIKONAL_RESTRICT slowness_squared,
                                               float* EIKONAL_RESTRICT traveltime, Queue& heap,
                                               int index, int ix, int iy, int iz) {
    if (ix > 0) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index - metrics.stride_x, ix - 1, iy, iz);
    }
    if (ix + 1 < metrics.nx) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index + metrics.stride_x, ix + 1, iy, iz);
    }
    if (iy > 0) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index - metrics.stride_y, ix, iy - 1, iz);
    }
    if (iy + 1 < metrics.ny) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index + metrics.stride_y, ix, iy + 1, iz);
    }
    if (iz > 0) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index - metrics.stride_z, ix, iy, iz - 1);
    }
    if (iz + 1 < metrics.nz) {
        try_update_3d<Order>(metrics, state, slowness_squared, traveltime, heap,
                             index + metrics.stride_z, ix, iy, iz + 1);
    }
}

template <int Order, class Queue>
EIKONAL_NOINLINE void run_marching_loop_3d(const GridMetrics3D& metrics,
                                           unsigned char* EIKONAL_RESTRICT state,
                                           const float* EIKONAL_RESTRICT slowness_squared,
                                           float* EIKONAL_RESTRICT traveltime, Queue& heap) {
    while (!heap.empty()) {
        const int index = heap.pop_min();
        state[index] = kAcceptedState;
        const int ix = index / metrics.stride_x;
        const int remainder = index - (ix * metrics.stride_x);
        const int iy = remainder / metrics.stride_y;
        const int iz = remainder - (iy * metrics.stride_y);
        update_neighbors_3d<Order>(metrics, state, slowness_squared, traveltime, heap, index, ix,
                                   iy, iz);
    }
}

template <int Order>
void solve_order(const Grid3D& grid, std::span<const float> slowness_squared,
                 std::span<const PointSource3D> sources, std::span<float> traveltime) {
    const GridMetrics3D metrics(grid);
    std::vector<unsigned char> state(grid.size(), kFarState);
#ifdef EIKONAL_DELAYED_VARIANT
    using Queue = detail::BucketQueue<true>;
#else
    using Queue = BucketQueue;
#endif
    Queue heap(grid.size());

    initialize_sources(grid, metrics, slowness_squared, sources, state, traveltime, heap);
    auto* EIKONAL_RESTRICT state_data = state.data();
    const auto* EIKONAL_RESTRICT slowness_squared_data = slowness_squared.data();
    auto* EIKONAL_RESTRICT traveltime_data = traveltime.data();
    run_marching_loop_3d<Order>(metrics, state_data, slowness_squared_data, traveltime_data, heap);
}

} // namespace

#ifdef EIKONAL_DELAYED_VARIANT
void detail::solve_delayed_fd_3d(const Grid3D& grid, std::span<const float> input,
                                 std::span<const PointSource3D> sources, std::span<float> times,
                                 EikonalScheme scheme) {
    if (scheme == EikonalScheme::finite_difference_first_order) {
        solve_order<1>(grid, input, sources, times);
    } else {
        solve_order<2>(grid, input, sources, times);
    }
}
#else

void DirtyNastyFmm::solve_first_order_3d(const Grid3D& grid,
                                         std::span<const float> slowness_squared,
                                         std::span<const PointSource3D> sources,
                                         std::span<float> traveltime) {
    solve_order<1>(grid, slowness_squared, sources, traveltime);
}

void DirtyNastyFmm::solve_second_order_3d(const Grid3D& grid,
                                          std::span<const float> slowness_squared,
                                          std::span<const PointSource3D> sources,
                                          std::span<float> traveltime) {
    solve_order<2>(grid, slowness_squared, sources, traveltime);
}

#endif

#undef EIKONAL_ALWAYS_INLINE
#undef EIKONAL_NOINLINE
#undef EIKONAL_RESTRICT

} // namespace eikonal
