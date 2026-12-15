#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace eikonal::detail {

enum class CompactCandidateStatus : std::uint8_t {
    accepted,
    diagonal_not_upwind,
    denominator_too_small,
    non_finite,
    non_causal,
};

struct CompactCandidate2D {
    float value = std::numeric_limits<float>::infinity();
    float rho = std::numeric_limits<float>::quiet_NaN();
    CompactCandidateStatus status = CompactCandidateStatus::non_finite;
};

[[nodiscard]] inline float compact_1d_candidate(float neighbor_time, float center_slowness,
                                                float neighbor_slowness, float step) {
    return neighbor_time + (step * std::sqrt(center_slowness * neighbor_slowness));
}

template <bool ComputeRho = false>
[[nodiscard]] inline CompactCandidate2D
compact_2d_candidate(float x_time, float x_slowness, float z_time, float z_slowness,
                     float diagonal_time, float center_slowness, float inv_dx2, float inv_dz2,
                     float weight_sum, float dx, float dz) {
    if (diagonal_time > std::min(x_time, z_time)) {
        return {.status = CompactCandidateStatus::diagonal_not_upwind};
    }

    const float x_delta = x_time - diagonal_time;
    const float z_delta = z_time - diagonal_time;
    const float denominator = (inv_dx2 * z_delta) + (inv_dz2 * x_delta);
    const float denominator_scale =
        (inv_dx2 * (z_time + diagonal_time)) + (inv_dz2 * (x_time + diagonal_time));
    constexpr float roundoff_factor = 8.0F;
    const float denominator_tolerance =
        roundoff_factor * std::numeric_limits<float>::epsilon() * denominator_scale;
    if (!(denominator > denominator_tolerance)) {
        return {.status = CompactCandidateStatus::denominator_too_small};
    }

    const float slowness_term = center_slowness * (x_slowness + z_slowness - center_slowness);
    const float numerator = slowness_term + (weight_sum * x_delta * z_delta);
    const float candidate = diagonal_time + (numerator / denominator);
    if (!std::isfinite(candidate)) {
        return {.status = CompactCandidateStatus::non_finite};
    }
    if (candidate < std::max(x_time, z_time)) {
        return {.status = CompactCandidateStatus::non_causal};
    }

    if constexpr (ComputeRho) {
        const float rho_denominator = center_slowness * ((1.0F / dx) + (1.0F / dz));
        const float rho = rho_denominator > 0.0F ? (2.0F * denominator) / rho_denominator
                                                 : std::numeric_limits<float>::quiet_NaN();
        return {.value = candidate, .rho = rho, .status = CompactCandidateStatus::accepted};
    }
    return {.value = candidate, .status = CompactCandidateStatus::accepted};
}

template <bool ComputeRho = false>
[[nodiscard]] inline CompactCandidate2D
compact_2d_candidate_uniform(float x_time, float x_slowness, float z_time, float z_slowness,
                             float diagonal_time, float center_slowness, float step_squared,
                             float step) {
    if (diagonal_time > std::min(x_time, z_time)) {
        return {.status = CompactCandidateStatus::diagonal_not_upwind};
    }

    const float x_delta = x_time - diagonal_time;
    const float z_delta = z_time - diagonal_time;
    const float denominator = x_delta + z_delta;
    constexpr float roundoff_factor = 8.0F;
    const float denominator_scale = x_time + z_time + (2.0F * diagonal_time);
    const float denominator_tolerance =
        roundoff_factor * std::numeric_limits<float>::epsilon() * denominator_scale;
    if (!(denominator > denominator_tolerance)) {
        return {.status = CompactCandidateStatus::denominator_too_small};
    }

    const float slowness_term =
        step_squared * center_slowness * (x_slowness + z_slowness - center_slowness);
    const float numerator = slowness_term + (2.0F * x_delta * z_delta);
    const float candidate = diagonal_time + (numerator / denominator);
    if (!std::isfinite(candidate)) {
        return {.status = CompactCandidateStatus::non_finite};
    }
    if (candidate < std::max(x_time, z_time)) {
        return {.status = CompactCandidateStatus::non_causal};
    }

    if constexpr (ComputeRho) {
        const float rho_denominator = center_slowness * step;
        const float rho = rho_denominator > 0.0F ? denominator / rho_denominator
                                                 : std::numeric_limits<float>::quiet_NaN();
        return {.value = candidate, .rho = rho, .status = CompactCandidateStatus::accepted};
    }
    return {.value = candidate, .status = CompactCandidateStatus::accepted};
}

} // namespace eikonal::detail
