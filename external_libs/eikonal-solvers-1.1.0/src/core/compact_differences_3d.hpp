#pragma once

#include "compact_differences_2d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace eikonal::detail {

struct CompactCandidate3D {
    float value = std::numeric_limits<float>::infinity();
    CompactCandidateStatus status = CompactCandidateStatus::non_finite;
};

template <bool UniformGrid>
[[nodiscard]] inline CompactCandidate3D
compact_3d_candidate_impl(float x_time, float x_slowness, float y_time, float y_slowness,
                          float z_time, float z_slowness, float xy_time, float xz_time,
                          float yz_time, float corner_time, float center_slowness, float inv_dx2,
                          float inv_dy2, float inv_dz2, float step_squared) {
    if (corner_time > std::min({xy_time, xz_time, yz_time}) || xy_time > std::min(x_time, y_time) ||
        xz_time > std::min(x_time, z_time) || yz_time > std::min(y_time, z_time)) {
        return {.status = CompactCandidateStatus::diagonal_not_upwind};
    }

    const float x_delta = x_time - corner_time;
    const float y_delta = y_time - corner_time;
    const float z_delta = z_time - corner_time;
    const float xy_delta = xy_time - corner_time;
    const float xz_delta = xz_time - corner_time;
    const float yz_delta = yz_time - corner_time;
    float denominator = 0.0F;
    float denominator_scale = 0.0F;
    float geometry_term = 0.0F;
    float slowness_term =
        center_slowness * (x_slowness + y_slowness + z_slowness - (2.0F * center_slowness));
    if constexpr (UniformGrid) {
        denominator = xy_delta + xz_delta + yz_delta;
        denominator_scale = xy_time + xz_time + yz_time + (3.0F * corner_time);
        geometry_term = (x_delta * yz_delta) + (y_delta * xz_delta) + (z_delta * xy_delta);
        slowness_term *= step_squared;
    } else {
        denominator = (inv_dz2 * xy_delta) + (inv_dy2 * xz_delta) + (inv_dx2 * yz_delta);
        denominator_scale = (inv_dz2 * (xy_time + corner_time)) +
                            (inv_dy2 * (xz_time + corner_time)) +
                            (inv_dx2 * (yz_time + corner_time));
        geometry_term = (inv_dx2 * x_delta * yz_delta) + (inv_dy2 * y_delta * xz_delta) +
                        (inv_dz2 * z_delta * xy_delta);
    }
    constexpr float roundoff_factor = 8.0F;
    const float denominator_tolerance =
        roundoff_factor * std::numeric_limits<float>::epsilon() * denominator_scale;
    if (!(denominator > denominator_tolerance)) {
        return {.status = CompactCandidateStatus::denominator_too_small};
    }

    const float candidate = corner_time + ((geometry_term + slowness_term) / denominator);
    if (!std::isfinite(candidate)) {
        return {.status = CompactCandidateStatus::non_finite};
    }
    if (candidate < std::max({x_time, y_time, z_time})) {
        return {.status = CompactCandidateStatus::non_causal};
    }

    return {.value = candidate, .status = CompactCandidateStatus::accepted};
}

[[nodiscard]] inline CompactCandidate3D
compact_3d_candidate(float x_time, float x_slowness, float y_time, float y_slowness, float z_time,
                     float z_slowness, float xy_time, float xz_time, float yz_time,
                     float corner_time, float center_slowness, float inv_dx2, float inv_dy2,
                     float inv_dz2) {
    return compact_3d_candidate_impl<false>(x_time, x_slowness, y_time, y_slowness, z_time,
                                            z_slowness, xy_time, xz_time, yz_time, corner_time,
                                            center_slowness, inv_dx2, inv_dy2, inv_dz2, 0.0F);
}

[[nodiscard]] inline CompactCandidate3D
compact_3d_candidate_uniform(float x_time, float x_slowness, float y_time, float y_slowness,
                             float z_time, float z_slowness, float xy_time, float xz_time,
                             float yz_time, float corner_time, float center_slowness,
                             float step_squared) {
    return compact_3d_candidate_impl<true>(x_time, x_slowness, y_time, y_slowness, z_time,
                                           z_slowness, xy_time, xz_time, yz_time, corner_time,
                                           center_slowness, 0.0F, 0.0F, 0.0F, step_squared);
}

} // namespace eikonal::detail
