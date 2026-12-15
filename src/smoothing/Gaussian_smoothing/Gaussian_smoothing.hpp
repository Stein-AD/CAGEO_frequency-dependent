#pragma once

#include <vector>

struct Settings;

namespace gaussian
{
struct Window
{
    float sigma_x, sigma_y, sigma_z;
    int radius_x, radius_y, radius_z;
};

// Use configured sigmas or match the Fresnel window:
// sigma_i = v_max/(sqrt(8)*freq*spacing_i), in grid samples.
// radius_i = floor(v_max/(2*freq*spacing_i)) + 1, without a grid-size cap.
Window MakeWindow(const Settings& settings, const std::vector<float>& velocity);

// Input and output are velocities. smooth_slowness averages 1/v
// and converts back before the shared pipeline computes traveltimes.
std::vector<float> smooth(const Settings& settings, const std::vector<float>& velocity,
                          const Window& window, bool smooth_slowness);
}
