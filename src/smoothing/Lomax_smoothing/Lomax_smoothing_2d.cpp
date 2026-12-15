#include "Lomax_smoothing_2d.hpp"
#include "../../config_parser/config_parser.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace
{

float Interpolate(const Settings& s, const std::vector<float>& velocity, float x, float z)
{
    const int ix = static_cast<int>(x);
    const int iz = static_cast<int>(z);
    const int jx = std::min(ix + 1, s.nx - 1);
    const int jz = std::min(iz + 1, s.nz - 1);
    const int row = ix * s.nz;
    const int next_row = jx * s.nz;
    const float a = velocity[row + iz] + (velocity[row + jz] - velocity[row + iz]) * (z - iz);
    const float b = velocity[next_row + iz] + (velocity[next_row + jz] - velocity[next_row + iz]) * (z - iz);
    return a + (b - a) * (x - ix);
}
}

std::vector<float> lomax::smooth_along_wavefront_2d(
    const Settings& s, float frequency, const std::vector<float>& velocity,
    const std::vector<float>& normal_x, const std::vector<float>& normal_z)
{
    if (s.nx <= 0 || s.nz <= 0 || s.nx > std::numeric_limits<int>::max() / s.nz)
        throw std::invalid_argument("Invalid Lomax grid size");
    const int count = s.nx * s.nz;
    if (std::ssize(velocity) != count || std::ssize(normal_x) != count || std::ssize(normal_z) != count)
        throw std::invalid_argument("Lomax arrays must contain nx * nz values");

    const float samples_per_second = frequency * s.N_cp;
    const float weight_scale = s.N_cp * s.alpha;
    std::vector<float> output(count);
    for (int ix = 0; ix < s.nx; ++ix)
        for (int iz = 0; iz < s.nz; ++iz)
        {
            const int index = ix * s.nz + iz;
            const float v0 = velocity[index];
            const float step = s.theta_max * v0 / samples_per_second;
            float sum = v0;
            float weight_sum = 1.0f;

            // The wavefront tangent is (normal_z, -normal_x). The window,
            // wavelength and weights follow the original two-sided algorithm.
            for (int side : {-1, 1})
                for (int sample = 0; sample < s.N_cp; ++sample)
                {
                    const int point = sample + 1;
                    const float x = ix + side * step * point * normal_z[index] / s.dx;
                    const float z = iz - side * step * point * normal_x[index] / s.dz;
                    if (!(x >= 0 && x <= s.nx - 1 && z >= 0 && z <= s.nz - 1))
                        break;
                    const float relative_distance = point / weight_scale;
                    const float weight = std::exp(-4.0f * std::log(2.0f) * relative_distance * relative_distance);
                    sum += Interpolate(s, velocity, x, z) * weight;
                    weight_sum += weight;
                }
            output[index] = sum / weight_sum;
        }
    return output;
}
