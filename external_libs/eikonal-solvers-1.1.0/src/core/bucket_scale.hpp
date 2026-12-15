#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <eikonal/grid2d.hpp>
#include <eikonal/grid3d.hpp>
#include <eikonal/source.hpp>
#include <span>
#include <stdexcept>

namespace eikonal::detail {

constexpr float kBucketTimeKeyScale = 10000.0F;
constexpr std::size_t kMaximumBucketHeadCount = std::size_t{16} * 1024U * 1024U;

template <bool InputIsSquared> [[nodiscard]] inline float source_slowness(float value) {
    if (!(value > 0.0F) || !std::isfinite(value)) {
        throw std::invalid_argument("Source slowness must be positive and finite");
    }
    if constexpr (InputIsSquared) {
        return std::sqrt(value);
    }
    return value;
}

[[nodiscard]] inline int nearest_bucket_axis_index(float coordinate, float origin, float step,
                                                   int samples) {
    return std::clamp(static_cast<int>(std::lround((coordinate - origin) / step)), 0, samples - 1);
}

inline void validate_buckets_per_source_cell(float value, float estimated_maximum_key) {
    constexpr float minimum_buckets_per_cell = 1.0F;
    if (value < minimum_buckets_per_cell) {
        throw std::invalid_argument(
            "The fixed 100 us bucket step is too coarse for this traveltime scale");
    }
    if (estimated_maximum_key >= static_cast<float>(kMaximumBucketHeadCount)) {
        throw std::invalid_argument(
            "The fixed 100 us bucket step would require an excessive key range");
    }
}

template <bool InputIsSquared>
inline void validate_bucket_scale(const Grid2D& grid, std::span<const float> input,
                                  std::span<const PointSource2D> sources) {
    const float minimum_step = std::min(grid.dx, grid.dz);
    const float extent_x = static_cast<float>(grid.nx - 1) * grid.dx;
    const float extent_z = static_cast<float>(grid.nz - 1) * grid.dz;
    const float domain_diagonal = std::hypot(extent_x, extent_z);
    for (const PointSource2D& source : sources) {
        const int ix = nearest_bucket_axis_index(source.x, grid.x0, grid.dx, grid.nx);
        const int iz = nearest_bucket_axis_index(source.z, grid.z0, grid.dz, grid.nz);
        const float slowness =
            source_slowness<InputIsSquared>(input[grid.column_major_index(ix, iz)]);
        validate_buckets_per_source_cell(kBucketTimeKeyScale * minimum_step * slowness,
                                         kBucketTimeKeyScale *
                                             (source.time + domain_diagonal * slowness));
    }
}

template <bool InputIsSquared>
inline void validate_bucket_scale(const Grid3D& grid, std::span<const float> input,
                                  std::span<const PointSource3D> sources) {
    const float minimum_step = std::min({grid.dx, grid.dy, grid.dz});
    const float extent_x = static_cast<float>(grid.nx - 1) * grid.dx;
    const float extent_y = static_cast<float>(grid.ny - 1) * grid.dy;
    const float extent_z = static_cast<float>(grid.nz - 1) * grid.dz;
    const float domain_diagonal = std::hypot(extent_x, extent_y, extent_z);
    for (const PointSource3D& source : sources) {
        const int ix = nearest_bucket_axis_index(source.x, grid.x0, grid.dx, grid.nx);
        const int iy = nearest_bucket_axis_index(source.y, grid.y0, grid.dy, grid.ny);
        const int iz = nearest_bucket_axis_index(source.z, grid.z0, grid.dz, grid.nz);
        const float slowness =
            source_slowness<InputIsSquared>(input[grid.column_major_index(ix, iy, iz)]);
        validate_buckets_per_source_cell(kBucketTimeKeyScale * minimum_step * slowness,
                                         kBucketTimeKeyScale *
                                             (source.time + domain_diagonal * slowness));
    }
}

} // namespace eikonal::detail
