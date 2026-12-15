#include "source_initialization.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <limits>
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

// NOLINTBEGIN(cppcoreguidelines-prefer-member-initializer)
struct Metrics2D {
    explicit Metrics2D(const Grid2D& grid)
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

struct Metrics3D {
    explicit Metrics3D(const Grid3D& grid)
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

struct QueueEntry {
    float time = 0.0F;
    int index = 0;
};

struct QueueEntryCompare {
    [[nodiscard]] bool operator()(QueueEntry lhs, QueueEntry rhs) const {
        return lhs.time > rhs.time;
    }
};

class LazyQueue {
public:
    void push(float time, int index) {
        heap_.push_back({.time = time, .index = index});
        std::ranges::push_heap(heap_, QueueEntryCompare{});
    }

    [[nodiscard]] bool empty() const {
        return heap_.empty();
    }

    [[nodiscard]] QueueEntry pop_min() {
        std::ranges::pop_heap(heap_, QueueEntryCompare{});
        const QueueEntry result = heap_.back();
        heap_.pop_back();
        return result;
    }

private:
    std::vector<QueueEntry> heap_;
};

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

void validate_spans(std::size_t expected_size, std::span<const float> slowness_squared,
                    std::span<float> traveltime) {
    if (slowness_squared.size() != expected_size) {
        throw std::invalid_argument("Slowness squared span size does not match grid size");
    }
    if (traveltime.size() != expected_size) {
        throw std::invalid_argument("Traveltime span size does not match grid size");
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

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const Metrics2D& metrics, int ix, int iz) {
    return iz + (metrics.nz * ix);
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE int linear_index(const Metrics3D& metrics, int ix, int iy,
                                                     int iz) {
    return iz + (metrics.nz * (iy + (metrics.ny * ix)));
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE bool is_accepted(const unsigned char* EIKONAL_RESTRICT state,
                                                     int index) {
    return state[index] == kAcceptedState;
}

void initialize_sources(const Grid2D& grid, const Metrics2D& metrics,
                        std::span<const float> slowness_squared,
                        std::span<const PointSource2D> sources, std::span<unsigned char> state,
                        std::span<float> traveltime, LazyQueue& queue) {
    (void)metrics;
    std::ranges::fill(traveltime, std::numeric_limits<float>::infinity());
    const auto seeds = detail::build_source_seeds(grid, slowness_squared, sources, true);
    const bool flexible = detail::has_different_source_times(sources);
    for (const auto& seed : seeds) {
        traveltime[seed.index] = seed.time;
        state[seed.index] = (seed.boundary || flexible) ? kFrontState : kAcceptedState;
        if (seed.boundary || flexible) {
            queue.push(seed.time, seed.index);
        }
    }
}

void initialize_sources(const Grid3D& grid, const Metrics3D& metrics,
                        std::span<const float> slowness_squared,
                        std::span<const PointSource3D> sources, std::span<unsigned char> state,
                        std::span<float> traveltime, LazyQueue& queue) {
    (void)metrics;
    std::ranges::fill(traveltime, std::numeric_limits<float>::infinity());
    const auto seeds = detail::build_source_seeds(grid, slowness_squared, sources, true);
    const bool flexible = detail::has_different_source_times(sources);
    for (const auto& seed : seeds) {
        traveltime[seed.index] = seed.time;
        state[seed.index] = (seed.boundary || flexible) ? kFrontState : kAcceptedState;
        if (seed.boundary || flexible) {
            queue.push(seed.time, seed.index);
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

struct Stencil {
    float value = std::numeric_limits<float>::infinity();
    float stencil = std::numeric_limits<float>::infinity();
    float weight = 0.0F;
    float step = 0.0F;
    bool has_value = false;
};

[[nodiscard]] EIKONAL_ALWAYS_INLINE float solve_three_stencils(float slowness_squared,
                                                               const Stencil& first,
                                                               const Stencil& second,
                                                               const Stencil& third) {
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

[[nodiscard]] EIKONAL_ALWAYS_INLINE Stencil make_axis_stencil(
    const unsigned char* EIKONAL_RESTRICT state, const float* EIKONAL_RESTRICT traveltime,
    int center, int coordinate, int samples, int stride, float inv_step2, float step,
    float second_order_inv_step2, float second_order_step, bool use_second_order) {
    Stencil result;
    float lower = 0.0F;
    float upper = 0.0F;
    bool has_lower = false;
    bool has_upper = false;

    if (coordinate > 0) {
        const int index = center - stride;
        if (is_accepted(state, index)) {
            lower = traveltime[index];
            has_lower = true;
        }
    }
    if (coordinate + 1 < samples) {
        const int index = center + stride;
        if (is_accepted(state, index)) {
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
        if (is_accepted(state, index)) {
            far_time = traveltime[index];
            has_far_time = true;
        }
    } else if (!use_lower && coordinate + 2 < samples) {
        const int index = center + (2 * stride);
        if (is_accepted(state, index)) {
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

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
update_2d(const Metrics2D& metrics, const unsigned char* EIKONAL_RESTRICT state,
          const float* EIKONAL_RESTRICT slowness_squared, const float* EIKONAL_RESTRICT traveltime,
          int center, int ix, int iz, bool use_second_order) {
    std::array<Stencil, 2> stencils{
        make_axis_stencil(state, traveltime, center, ix, metrics.nx, metrics.nz, metrics.inv_dx2,
                          metrics.dx, metrics.second_order_inv_dx2, metrics.second_order_dx_step,
                          use_second_order),
        make_axis_stencil(state, traveltime, center, iz, metrics.nz, 1, metrics.inv_dz2, metrics.dz,
                          metrics.second_order_inv_dz2, metrics.second_order_dz_step,
                          use_second_order),
    };
    std::ranges::sort(stencils,
                      [](const Stencil& lhs, const Stencil& rhs) { return lhs.value < rhs.value; });

    const float slowness2 = slowness_squared[center];
    if (stencils[1].has_value) {
        return solve_two_stencils(slowness2, stencils[0].value, stencils[0].stencil,
                                  stencils[0].weight, stencils[0].step, stencils[1].value,
                                  stencils[1].stencil, stencils[1].weight, stencils[1].step);
    }
    if (stencils[0].has_value) {
        return solve_single_stencil(slowness2, stencils[0].stencil, stencils[0].step);
    }
    return std::numeric_limits<float>::infinity();
}

[[nodiscard]] EIKONAL_ALWAYS_INLINE float
update_3d(const Metrics3D& metrics, const unsigned char* EIKONAL_RESTRICT state,
          const float* EIKONAL_RESTRICT slowness_squared, const float* EIKONAL_RESTRICT traveltime,
          int center, int ix, int iy, int iz, bool use_second_order) {
    std::array<Stencil, 3> stencils{
        make_axis_stencil(state, traveltime, center, ix, metrics.nx, metrics.stride_x,
                          metrics.inv_dx2, metrics.dx, metrics.second_order_inv_dx2,
                          metrics.second_order_dx_step, use_second_order),
        make_axis_stencil(state, traveltime, center, iy, metrics.ny, metrics.stride_y,
                          metrics.inv_dy2, metrics.dy, metrics.second_order_inv_dy2,
                          metrics.second_order_dy_step, use_second_order),
        make_axis_stencil(state, traveltime, center, iz, metrics.nz, metrics.stride_z,
                          metrics.inv_dz2, metrics.dz, metrics.second_order_inv_dz2,
                          metrics.second_order_dz_step, use_second_order),
    };
    std::ranges::sort(stencils,
                      [](const Stencil& lhs, const Stencil& rhs) { return lhs.value < rhs.value; });

    const float slowness2 = slowness_squared[center];
    if (stencils[2].has_value) {
        return solve_three_stencils(slowness2, stencils[0], stencils[1], stencils[2]);
    }
    if (stencils[1].has_value) {
        return solve_two_stencils(slowness2, stencils[0].value, stencils[0].stencil,
                                  stencils[0].weight, stencils[0].step, stencils[1].value,
                                  stencils[1].stencil, stencils[1].weight, stencils[1].step);
    }
    if (stencils[0].has_value) {
        return solve_single_stencil(slowness2, stencils[0].stencil, stencils[0].step);
    }
    return std::numeric_limits<float>::infinity();
}

template <int Order>
void solve_2d_impl(const Grid2D& grid, std::span<const float> slowness_squared,
                   std::span<const PointSource2D> sources, std::span<float> traveltime) {
    const Metrics2D metrics(grid);
    std::vector<unsigned char> state(grid.size(), kFarState);
    LazyQueue queue;
    initialize_sources(grid, metrics, slowness_squared, sources, state, traveltime, queue);

    while (!queue.empty()) {
        const QueueEntry entry = queue.pop_min();
        if (state[entry.index] == kAcceptedState || entry.time != traveltime[entry.index]) {
            continue;
        }
        state[entry.index] = kAcceptedState;
        const int ix = entry.index / metrics.nz;
        const int iz = entry.index - (ix * metrics.nz);
        const int index = entry.index;

        auto try_update = [&](int neighbor, int neighbor_ix, int neighbor_iz) {
            if (state[neighbor] == kAcceptedState) {
                return;
            }
            const float candidate =
                update_2d(metrics, state.data(), slowness_squared.data(), traveltime.data(),
                          neighbor, neighbor_ix, neighbor_iz, Order == 2);
            if (candidate < traveltime[neighbor]) {
                traveltime[neighbor] = candidate;
                state[neighbor] = kFrontState;
                queue.push(candidate, neighbor);
            }
        };

        if (ix > 0) {
            try_update(index - metrics.nz, ix - 1, iz);
        }
        if (ix + 1 < metrics.nx) {
            try_update(index + metrics.nz, ix + 1, iz);
        }
        if (iz > 0) {
            try_update(index - 1, ix, iz - 1);
        }
        if (iz + 1 < metrics.nz) {
            try_update(index + 1, ix, iz + 1);
        }
    }
}

template <int Order>
void solve_3d_impl(const Grid3D& grid, std::span<const float> slowness_squared,
                   std::span<const PointSource3D> sources, std::span<float> traveltime) {
    const Metrics3D metrics(grid);
    std::vector<unsigned char> state(grid.size(), kFarState);
    LazyQueue queue;
    initialize_sources(grid, metrics, slowness_squared, sources, state, traveltime, queue);

    while (!queue.empty()) {
        const QueueEntry entry = queue.pop_min();
        if (state[entry.index] == kAcceptedState || entry.time != traveltime[entry.index]) {
            continue;
        }
        state[entry.index] = kAcceptedState;
        const int ix = entry.index / metrics.stride_x;
        const int remainder = entry.index - (ix * metrics.stride_x);
        const int iy = remainder / metrics.stride_y;
        const int iz = remainder - (iy * metrics.stride_y);
        const int index = entry.index;

        auto try_update = [&](int neighbor, int neighbor_ix, int neighbor_iy, int neighbor_iz) {
            if (state[neighbor] == kAcceptedState) {
                return;
            }
            const float candidate =
                update_3d(metrics, state.data(), slowness_squared.data(), traveltime.data(),
                          neighbor, neighbor_ix, neighbor_iy, neighbor_iz, Order == 2);
            if (candidate < traveltime[neighbor]) {
                traveltime[neighbor] = candidate;
                state[neighbor] = kFrontState;
                queue.push(candidate, neighbor);
            }
        };

        if (ix > 0) {
            try_update(index - metrics.stride_x, ix - 1, iy, iz);
        }
        if (ix + 1 < metrics.nx) {
            try_update(index + metrics.stride_x, ix + 1, iy, iz);
        }
        if (iy > 0) {
            try_update(index - metrics.stride_y, ix, iy - 1, iz);
        }
        if (iy + 1 < metrics.ny) {
            try_update(index + metrics.stride_y, ix, iy + 1, iz);
        }
        if (iz > 0) {
            try_update(index - metrics.stride_z, ix, iy, iz - 1);
        }
        if (iz + 1 < metrics.nz) {
            try_update(index + metrics.stride_z, ix, iy, iz + 1);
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

void StrictFmm::solve(const Grid2D& grid, std::span<const float> slowness_squared,
                      std::span<const PointSource2D> sources, std::span<float> traveltime) {
    validate_grid(grid);
    validate_spans(grid.size(), slowness_squared, traveltime);
    validate_sources(grid, sources);

    if (scheme() == EikonalScheme::finite_difference_first_order) {
        solve_2d_impl<1>(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::finite_difference_second_order) {
        solve_2d_impl<2>(grid, slowness_squared, sources, traveltime);
        return;
    }
    throw std::logic_error("StrictFmm supports only finite-difference schemes");
}

void StrictFmm::solve(const Grid3D& grid, std::span<const float> slowness_squared,
                      std::span<const PointSource3D> sources, std::span<float> traveltime) {
    validate_grid(grid);
    validate_spans(grid.size(), slowness_squared, traveltime);
    validate_sources(grid, sources);

    if (grid.nx == 1 || grid.ny == 1 || grid.nz == 1) {
        const Grid2D flat_grid = make_2d_grid_from_flat_3d(grid);
        const std::vector<PointSource2D> flat_sources = make_2d_sources_from_flat_3d(grid, sources);
        solve(flat_grid, slowness_squared, flat_sources, traveltime);
        return;
    }

    if (scheme() == EikonalScheme::finite_difference_first_order) {
        solve_3d_impl<1>(grid, slowness_squared, sources, traveltime);
        return;
    }
    if (scheme() == EikonalScheme::finite_difference_second_order) {
        solve_3d_impl<2>(grid, slowness_squared, sources, traveltime);
        return;
    }
    throw std::logic_error("StrictFmm supports only finite-difference schemes");
}

#undef EIKONAL_ALWAYS_INLINE
#undef EIKONAL_RESTRICT

} // namespace eikonal
