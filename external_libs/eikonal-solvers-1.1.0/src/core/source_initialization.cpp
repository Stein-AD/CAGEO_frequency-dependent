#include "source_initialization.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eikonal::detail {
namespace {

struct AxisBox {
    int begin;
    int end;
};

[[nodiscard]] AxisBox source_box(float coordinate, float origin, float step, int count) {
    const int nearest =
        std::clamp(static_cast<int>(std::lround((coordinate - origin) / step)), 0, count - 1);
    return {.begin = std::max(0, nearest - 1), .end = std::min(count - 1, nearest + 1)};
}

[[nodiscard]] bool is_boundary(int index, AxisBox box, int count) {
    return count > 1 && (index == box.begin || index == box.end);
}

[[nodiscard]] float local_time(float input, float distance_squared, bool input_is_squared,
                               float delay) {
    if (!(input > 0.0F) || !std::isfinite(input)) {
        throw std::invalid_argument("Source slowness must be positive and finite");
    }
    const float time = delay + (input_is_squared ? std::sqrt(input * distance_squared)
                                                 : input * std::sqrt(distance_squared));
    if (!std::isfinite(time)) {
        throw std::overflow_error("Local source time must be finite");
    }
    return time;
}

void merge_seeds(std::vector<SourceSeed>& seeds) {
    std::ranges::sort(seeds, {}, &SourceSeed::index);
    std::size_t count = 0;
    for (const SourceSeed seed : seeds) {
        if (count > 0 && seeds[count - 1].index == seed.index) {
            SourceSeed& previous = seeds[count - 1];
            previous.time = std::min(previous.time, seed.time);
            previous.boundary = previous.boundary || seed.boundary;
        } else {
            seeds[count++] = seed;
        }
    }
    seeds.resize(count);
}

} // namespace

std::vector<SourceSeed> build_source_seeds(const Grid2D& grid, std::span<const float> input,
                                           std::span<const PointSource2D> sources,
                                           bool input_is_squared) {
    std::vector<SourceSeed> seeds;
    seeds.reserve(sources.size() * 9U);
    for (const PointSource2D& source : sources) {
        const AxisBox x = source_box(source.x, grid.x0, grid.dx, grid.nx);
        const AxisBox z = source_box(source.z, grid.z0, grid.dz, grid.nz);
        const float source_input =
            input[grid.column_major_index((x.begin + x.end) / 2, (z.begin + z.end) / 2)];
        for (int ix = x.begin; ix <= x.end; ++ix) {
            const float delta_x = source.x - (grid.x0 + static_cast<float>(ix) * grid.dx);
            for (int iz = z.begin; iz <= z.end; ++iz) {
                const float delta_z = source.z - (grid.z0 + static_cast<float>(iz) * grid.dz);
                seeds.push_back({static_cast<int>(grid.column_major_index(ix, iz)),
                                 local_time(source_input, (delta_x * delta_x) + (delta_z * delta_z),
                                            input_is_squared, source.time),
                                 is_boundary(ix, x, grid.nx) || is_boundary(iz, z, grid.nz)});
            }
        }
    }
    if (sources.size() > 1) {
        merge_seeds(seeds);
    }
    return seeds;
}

std::vector<SourceSeed> build_source_seeds(const Grid3D& grid, std::span<const float> input,
                                           std::span<const PointSource3D> sources,
                                           bool input_is_squared) {
    std::vector<SourceSeed> seeds;
    seeds.reserve(sources.size() * 27U);
    for (const PointSource3D& source : sources) {
        const AxisBox x = source_box(source.x, grid.x0, grid.dx, grid.nx);
        const AxisBox y = source_box(source.y, grid.y0, grid.dy, grid.ny);
        const AxisBox z = source_box(source.z, grid.z0, grid.dz, grid.nz);
        const float source_input = input[grid.column_major_index(
            (x.begin + x.end) / 2, (y.begin + y.end) / 2, (z.begin + z.end) / 2)];
        for (int ix = x.begin; ix <= x.end; ++ix) {
            const float delta_x = source.x - (grid.x0 + static_cast<float>(ix) * grid.dx);
            for (int iy = y.begin; iy <= y.end; ++iy) {
                const float delta_y = source.y - (grid.y0 + static_cast<float>(iy) * grid.dy);
                for (int iz = z.begin; iz <= z.end; ++iz) {
                    const float delta_z = source.z - (grid.z0 + static_cast<float>(iz) * grid.dz);
                    seeds.push_back(
                        {static_cast<int>(grid.column_major_index(ix, iy, iz)),
                         local_time(source_input,
                                    (delta_x * delta_x) + (delta_y * delta_y) + (delta_z * delta_z),
                                    input_is_squared, source.time),
                         is_boundary(ix, x, grid.nx) || is_boundary(iy, y, grid.ny) ||
                             is_boundary(iz, z, grid.nz)});
                }
            }
        }
    }
    if (sources.size() > 1) {
        merge_seeds(seeds);
    }
    return seeds;
}

} // namespace eikonal::detail
