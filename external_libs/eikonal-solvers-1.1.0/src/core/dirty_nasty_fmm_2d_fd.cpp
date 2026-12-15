#include "bucket_queue.hpp"
#include "bucket_scale.hpp"
#include "delayed_fmm.hpp"
#include "source_initialization.hpp"

#include <algorithm>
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
#define EIKONAL_RESTRICT __restrict__
#else
#define EIKONAL_ALWAYS_INLINE inline
#define EIKONAL_RESTRICT
#endif

// NOLINTBEGIN(cppcoreguidelines-prefer-member-initializer)
struct GridMetrics2D {
    explicit GridMetrics2D(const Grid2D& grid)
        : nx(grid.nx), nz(grid.nz), dx(grid.dx), dz(grid.dz), two_nz(2 * grid.nz),
          last_x_begin((grid.nx - 1) * grid.nz), second_last_x_begin((grid.nx - 2) * grid.nz) {
        inv_dx2 = 1.0F / (grid.dx * grid.dx);
        inv_dz2 = 1.0F / (grid.dz * grid.dz);
        second_order_inv_dx2 = 2.25F * inv_dx2;
        second_order_inv_dz2 = 2.25F * inv_dz2;
        second_order_dx_step = grid.dx / 1.5F;
        second_order_dz_step = grid.dz / 1.5F;
    }

    int nx;
    int nz;
    float dx;
    float dz;
    float inv_dx2 = 0.0F;
    float inv_dz2 = 0.0F;
    float second_order_inv_dx2 = 0.0F;
    float second_order_inv_dz2 = 0.0F;
    float second_order_dx_step = 0.0F;
    float second_order_dz_step = 0.0F;
    int two_nz;
    int last_x_begin;
    int second_last_x_begin;
};

// NOLINTEND(cppcoreguidelines-prefer-member-initializer)

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const GridMetrics2D& metrics, int ix, int iz) {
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
void initialize_sources(const Grid2D& grid, const GridMetrics2D& metrics,
                        std::span<const float> slowness_squared,
                        std::span<const PointSource2D> sources, std::span<unsigned char> state,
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

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
solve_two_stencils_uniform(float slowness_squared, float first_value, float first_stencil,
                           float second_value, float second_stencil, float step) {
    if (second_value < first_value) {
        std::swap(first_value, second_value);
        std::swap(first_stencil, second_stencil);
    }

    const float delta = second_stencil - first_stencil;
    const float discriminant = (2.0F * slowness_squared * step * step) - (delta * delta);
    if (discriminant >= 0.0F) {
        const float candidate = second_stencil + (0.5F * (-delta + std::sqrt(discriminant)));
        if (candidate > second_value) {
            return candidate;
        }
    }
    return solve_single_stencil(slowness_squared, first_stencil, step);
}

template <bool UniformGrid>
[[nodiscard]] EIKONAL_ALWAYS_INLINE float
first_order_update(const GridMetrics2D& metrics, const unsigned char* EIKONAL_RESTRICT state,
                   const float* EIKONAL_RESTRICT slowness_squared,
                   const float* EIKONAL_RESTRICT traveltime, int center, int iz) {
    bool has_x = false;
    bool has_z = false;
    float tx = 0.0F;
    float tz = 0.0F;

    if (center >= metrics.nz) {
        const int index = center - metrics.nz;
        if (is_known(state, index)) {
            tx = traveltime[index];
            has_x = true;
        }
    }
    if (center < metrics.last_x_begin) {
        const int index = center + metrics.nz;
        if (is_known(state, index)) {
            tx = has_x ? std::min(tx, traveltime[index]) : traveltime[index];
            has_x = true;
        }
    }
    if (iz > 0) {
        const int index = center - 1;
        if (is_known(state, index)) {
            tz = traveltime[index];
            has_z = true;
        }
    }
    if (iz + 1 < metrics.nz) {
        const int index = center + 1;
        if (is_known(state, index)) {
            tz = has_z ? std::min(tz, traveltime[index]) : traveltime[index];
            has_z = true;
        }
    }

    const float slowness2 = slowness_squared[center];
    if (has_x && has_z) {
        if constexpr (UniformGrid) {
            return solve_two_stencils_uniform(slowness2, tx, tx, tz, tz, metrics.dx);
        }
        return solve_two_stencils(slowness2, tx, tx, metrics.inv_dx2, metrics.dx, tz, tz,
                                  metrics.inv_dz2, metrics.dz);
    }

    if (has_x) {
        return tx + (std::sqrt(slowness2) * metrics.dx);
    }
    if (has_z) {
        return tz + (std::sqrt(slowness2) * metrics.dz);
    }

    return std::numeric_limits<float>::infinity();
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
second_order_update(const GridMetrics2D& metrics, const unsigned char* EIKONAL_RESTRICT state,
                    const float* EIKONAL_RESTRICT slowness_squared,
                    const float* EIKONAL_RESTRICT traveltime, int center, int iz) {
    bool has_left = false;
    bool has_right = false;
    bool has_up = false;
    bool has_down = false;
    float left = 0.0F;
    float right = 0.0F;
    float up = 0.0F;
    float down = 0.0F;

    if (center >= metrics.nz) {
        const int index = center - metrics.nz;
        if (is_known(state, index)) {
            left = traveltime[index];
            has_left = true;
        }
    }
    if (center < metrics.last_x_begin) {
        const int index = center + metrics.nz;
        if (is_known(state, index)) {
            right = traveltime[index];
            has_right = true;
        }
    }
    if (iz > 0) {
        const int index = center - 1;
        if (is_known(state, index)) {
            up = traveltime[index];
            has_up = true;
        }
    }
    if (iz + 1 < metrics.nz) {
        const int index = center + 1;
        if (is_known(state, index)) {
            down = traveltime[index];
            has_down = true;
        }
    }

    bool has_x_stencil = false;
    float x_value = 0.0F;
    float x_stencil = 0.0F;
    float x_weight = 0.0F;
    float x_step = 0.0F;
    if (has_left || has_right) {
        const bool use_left = has_left && (!has_right || left <= right);
        const float near_time = use_left ? left : right;
        x_value = near_time;
        x_stencil = near_time;
        x_weight = metrics.inv_dx2;
        x_step = metrics.dx;

        bool has_far_time = false;
        float far_time = 0.0F;
        if (use_left && center >= metrics.two_nz) {
            const int index = center - metrics.two_nz;
            if (is_known(state, index)) {
                far_time = traveltime[index];
                has_far_time = true;
            }
        } else if (!use_left && center < metrics.second_last_x_begin) {
            const int index = center + metrics.two_nz;
            if (is_known(state, index)) {
                far_time = traveltime[index];
                has_far_time = true;
            }
        }
        if (has_far_time && near_time >= far_time) {
            x_stencil = ((4.0F * near_time) - far_time) / 3.0F;
            x_weight = metrics.second_order_inv_dx2;
            x_step = metrics.second_order_dx_step;
        }
        has_x_stencil = true;
    }

    bool has_z_stencil = false;
    float z_value = 0.0F;
    float z_stencil = 0.0F;
    float z_weight = 0.0F;
    float z_step = 0.0F;
    if (has_up || has_down) {
        const bool use_up = has_up && (!has_down || up <= down);
        const float near_time = use_up ? up : down;
        z_value = near_time;
        z_stencil = near_time;
        z_weight = metrics.inv_dz2;
        z_step = metrics.dz;

        bool has_far_time = false;
        float far_time = 0.0F;
        if (use_up && iz > 1) {
            const int index = center - 2;
            if (is_known(state, index)) {
                far_time = traveltime[index];
                has_far_time = true;
            }
        } else if (!use_up && iz + 2 < metrics.nz) {
            const int index = center + 2;
            if (is_known(state, index)) {
                far_time = traveltime[index];
                has_far_time = true;
            }
        }
        if (has_far_time && near_time >= far_time) {
            z_stencil = ((4.0F * near_time) - far_time) / 3.0F;
            z_weight = metrics.second_order_inv_dz2;
            z_step = metrics.second_order_dz_step;
        }
        has_z_stencil = true;
    }

    const float slowness2 = slowness_squared[center];
    if (has_x_stencil && has_z_stencil) {
        return solve_two_stencils(slowness2, x_value, x_stencil, x_weight, x_step, z_value,
                                  z_stencil, z_weight, z_step);
    }
    if (has_x_stencil) {
        return solve_single_stencil(slowness2, x_stencil, x_step);
    }
    if (has_z_stencil) {
        return solve_single_stencil(slowness2, z_stencil, z_step);
    }

    return std::numeric_limits<float>::infinity();
}

template <int Order, bool UniformGrid, class Queue>
EIKONAL_ALWAYS_INLINE void
try_update(const GridMetrics2D& metrics, unsigned char* EIKONAL_RESTRICT state,
           const float* EIKONAL_RESTRICT slowness_squared, float* EIKONAL_RESTRICT traveltime,
           Queue& heap, int index, int iz) {
    if (is_accepted(state, index)) {
        return;
    }

    float candidate = std::numeric_limits<float>::infinity();
    if constexpr (Order == 1) {
        candidate = first_order_update<UniformGrid>(metrics, state, slowness_squared, traveltime,
                                                    index, iz);
    } else {
        candidate = second_order_update(metrics, state, slowness_squared, traveltime, index, iz);
    }

    if (candidate < traveltime[index]) {
        traveltime[index] = candidate;
        push_or_decrease(state, heap, index, candidate);
    }
}

template <int Order, bool UniformGrid, class Queue>
EIKONAL_ALWAYS_INLINE void
update_neighbors(const GridMetrics2D& metrics, unsigned char* EIKONAL_RESTRICT state,
                 const float* EIKONAL_RESTRICT slowness_squared, float* EIKONAL_RESTRICT traveltime,
                 Queue& heap, int index, int iz) {
    if (index >= metrics.nz) {
        try_update<Order, UniformGrid>(metrics, state, slowness_squared, traveltime, heap,
                                       index - metrics.nz, iz);
    }
    if (index < metrics.last_x_begin) {
        try_update<Order, UniformGrid>(metrics, state, slowness_squared, traveltime, heap,
                                       index + metrics.nz, iz);
    }
    if (iz > 0) {
        try_update<Order, UniformGrid>(metrics, state, slowness_squared, traveltime, heap,
                                       index - 1, iz - 1);
    }
    if (iz + 1 < metrics.nz) {
        try_update<Order, UniformGrid>(metrics, state, slowness_squared, traveltime, heap,
                                       index + 1, iz + 1);
    }
}

template <int Order, bool UniformGrid, class Queue>
EIKONAL_ALWAYS_INLINE void run_marching_loop(const GridMetrics2D& metrics,
                                             unsigned char* EIKONAL_RESTRICT state,
                                             const float* EIKONAL_RESTRICT slowness_squared,
                                             float* EIKONAL_RESTRICT traveltime, Queue& heap) {
    while (!heap.empty()) {
        const int index = heap.pop_min();
        state[index] = kAcceptedState;
        update_neighbors<Order, UniformGrid>(metrics, state, slowness_squared, traveltime, heap,
                                             index, index % metrics.nz);
    }
}

template <int Order>
void solve_order(const Grid2D& grid, std::span<const float> slowness_squared,
                 std::span<const PointSource2D> sources, std::span<float> traveltime) {
    const GridMetrics2D metrics(grid);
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
    if constexpr (Order == 1) {
        if (grid.dx == grid.dz) {
            run_marching_loop<Order, true>(metrics, state_data, slowness_squared_data,
                                           traveltime_data, heap);
            return;
        }
    }
    run_marching_loop<Order, false>(metrics, state_data, slowness_squared_data, traveltime_data,
                                    heap);
}

} // namespace

#ifdef EIKONAL_DELAYED_VARIANT
void detail::solve_delayed_fd_2d(const Grid2D& grid, std::span<const float> input,
                                 std::span<const PointSource2D> sources, std::span<float> times,
                                 EikonalScheme scheme) {
    if (scheme == EikonalScheme::finite_difference_first_order) {
        solve_order<1>(grid, input, sources, times);
    } else {
        solve_order<2>(grid, input, sources, times);
    }
}
#else

void DirtyNastyFmm::solve_first_order(const Grid2D& grid, std::span<const float> slowness_squared,
                                      std::span<const PointSource2D> sources,
                                      std::span<float> traveltime) {
    solve_order<1>(grid, slowness_squared, sources, traveltime);
}

void DirtyNastyFmm::solve_second_order(const Grid2D& grid, std::span<const float> slowness_squared,
                                       std::span<const PointSource2D> sources,
                                       std::span<float> traveltime) {
    solve_order<2>(grid, slowness_squared, sources, traveltime);
}

#endif

#undef EIKONAL_ALWAYS_INLINE
#undef EIKONAL_RESTRICT

} // namespace eikonal
