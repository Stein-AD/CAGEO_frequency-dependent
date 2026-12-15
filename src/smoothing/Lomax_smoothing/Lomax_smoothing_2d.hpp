#pragma once

#include <vector>

struct Settings;

namespace lomax
{
// Port of Lomax_smoothing_2d.cpp from IterativeSmoothing_(Gauss,Lomax)_new.
// Arrays use index = iz + nz * ix. Normals must be normalized traveltime
// gradients; a zero normal preserves the velocity at that node.
std::vector<float> smooth_along_wavefront_2d(
    const Settings& settings, float frequency, const std::vector<float>& velocity,
    const std::vector<float>& normal_x, const std::vector<float>& normal_z);
}
