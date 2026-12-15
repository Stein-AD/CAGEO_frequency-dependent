#pragma once

#include <algorithm>
#include <eikonal/grid2d.hpp>
#include <eikonal/grid3d.hpp>
#include <eikonal/source.hpp>
#include <span>
#include <vector>

namespace eikonal::detail {

template <class Source>
[[nodiscard]] bool has_different_source_times(std::span<const Source> sources) {
    return sources.size() > 1 &&
           std::ranges::any_of(sources, [time = sources.front().time](const Source& source) {
               return source.time != time;
           });
}

struct SourceSeed {
    int index;
    float time;
    bool boundary;
};

// Build and merge local analytic candidates before assigning queue keys or states.
[[nodiscard]] std::vector<SourceSeed> build_source_seeds(const Grid2D& grid,
                                                         std::span<const float> input,
                                                         std::span<const PointSource2D> sources,
                                                         bool input_is_squared);
[[nodiscard]] std::vector<SourceSeed> build_source_seeds(const Grid3D& grid,
                                                         std::span<const float> input,
                                                         std::span<const PointSource3D> sources,
                                                         bool input_is_squared);

} // namespace eikonal::detail
