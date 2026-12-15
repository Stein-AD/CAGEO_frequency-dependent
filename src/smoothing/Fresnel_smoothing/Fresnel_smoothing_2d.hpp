#pragma once

#include <vector>

struct Settings;

namespace fresnel
{
struct Window2D
{
    int radius_x;
    int radius_z;
    // Local A in exp(-A * (p_tangent^2 + Kr * p_normal^2)).
    std::vector<float> coefficients;
};

// Isotropic Gaussian smoothing of alpha with the Fresnel radii and replicated edges.
Window2D prepare_window_2d(
    const Settings& settings, float frequency, const std::vector<float>& velocity);

// Arrays use iz + nz * ix. Input/output are velocities, including slowness mode.
// Normals are normalized gradients of the original model's traveltimes.
std::vector<float> smooth_2d(
    const Settings& settings, float frequency, const std::vector<float>& velocity,
    const std::vector<float>& normal_x, const std::vector<float>& normal_z,
    bool smooth_slowness = false);
}
