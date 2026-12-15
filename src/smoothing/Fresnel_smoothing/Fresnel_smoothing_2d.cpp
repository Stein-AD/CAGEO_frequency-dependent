#include "Fresnel_smoothing_2d.hpp"
#include "../Gaussian_smoothing/gaussian_smoothing_3d.hpp"
#include "../../config_parser/config_parser.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace
{
int Radius(float halfwidth, float spacing)
{
    const float radius = halfwidth / spacing + 1;
    if (!std::isfinite(radius) || radius >= (std::numeric_limits<int>::max() - 1) / 2)
        throw std::runtime_error("Fresnel window is too large; increase frequency or grid spacing");
    return static_cast<int>(radius);
}

std::vector<float> ApplyWindow(
    const Settings& s, const std::vector<float>& values,
    const std::vector<float>& coefficients, const std::vector<float>& normal_x,
    const std::vector<float>& normal_z, int radius_x, int radius_z,
    bool smooth_slowness)
{
    std::vector<float> output(values.size());
    #pragma omp parallel for
    for (int ix = 0; ix < s.nx; ++ix)
        for (int iz = 0; iz < s.nz; ++iz)
        {
            const int index = ix * s.nz + iz;
            float weighted_sum = 0;
            float weight_sum = 0;
            for (int offset_x = -radius_x; offset_x <= radius_x; ++offset_x)
            {
                // Clamp the offset before addition to keep the index in range.
                const int x = ix + std::clamp(offset_x, -ix, s.nx - 1 - ix);
                const float px = offset_x * s.dx;
                for (int offset_z = -radius_z; offset_z <= radius_z; ++offset_z)
                {
                    const int z = iz + std::clamp(offset_z, -iz, s.nz - 1 - iz);
                    const int neighbour = x * s.nz + z;
                    const float pz = offset_z * s.dz;
                    const float distance = std::sqrtf(std::powf(px, 2) + std::powf(pz, 2));
                    float weight = 1;
                    if (distance > 0)
                    {
                        // Preserve the original float operation order for both exponentials.
                        const float projection = px * normal_x[neighbour] + pz * normal_z[neighbour];
                        const float cosine = projection / distance;
                        const float cosine_squared = std::powf(cosine, 2);
                        const float exponent = -coefficients[index] * std::powf(distance, 2);
                        const float tangent = std::expf(exponent * (1 - cosine_squared));
                        const float normal = std::expf(exponent * cosine_squared * s.Kr);
                        weight = tangent * normal;
                    }

                    if (smooth_slowness)
                        weighted_sum += weight / values[neighbour];
                    else
                        weighted_sum += weight * values[neighbour];
                    weight_sum += weight;
                }
            }
            if (smooth_slowness)
                output[index] = weight_sum / weighted_sum;
            else
                output[index] = weighted_sum / weight_sum;
        }
    return output;
}
}

fresnel::Window2D fresnel::prepare_window_2d(
    const Settings& s, float frequency, const std::vector<float>& velocity)
{
    if (s.nx <= 0 || s.nz <= 0 || s.ny != 1 || s.nx > std::numeric_limits<int>::max() / s.nz)
        throw std::invalid_argument("Fresnel requires a valid 2D x/z grid");
    const int count = s.nx * s.nz;
    if (std::ssize(velocity) != count)
        throw std::invalid_argument("Fresnel velocity must contain nx * nz values");

    float min_velocity = velocity.front();
    float max_velocity = velocity.front();
    for (float value : velocity)
    {
        min_velocity = std::min(min_velocity, value);
        max_velocity = std::max(max_velocity, value);
    }
    const float halfwidth = max_velocity / frequency / 2;
    const int radius_x = Radius(halfwidth, s.dx);
    const int radius_z = Radius(halfwidth, s.dz);

    const float scale = 4 * frequency * frequency;
    std::vector<float> raw_alpha(count);
    for (int i = 0; i < count; ++i)
        raw_alpha[i] = scale / (velocity[i] * velocity[i]);

    // Match exp(-4*f^2*r^2/v_min^2) and reuse the Fresnel cutoff and edge rule.
    const float sigma = min_velocity / (std::sqrt(8.0f) * frequency);
    std::vector<float> coefficients(count);
    Gauss::GaussianFilter3D(raw_alpha.data(), s.nx, 1, s.nz,
                           s.nx > 1, false, s.nz > 1,
                           sigma / s.dx, 1.0f, sigma / s.dz, coefficients.data(),
                           0, 0, 0, 4.0f, radius_x, 0, radius_z, true);
    return {radius_x, radius_z, std::move(coefficients)};
}

std::vector<float> fresnel::smooth_2d(
    const Settings& s, float frequency, const std::vector<float>& velocity,
    const std::vector<float>& normal_x, const std::vector<float>& normal_z,
    bool smooth_slowness)
{
    if (normal_x.size() != velocity.size() || normal_z.size() != velocity.size())
        throw std::invalid_argument("Fresnel normals must match the velocity grid");
    const Window2D window = prepare_window_2d(s, frequency, velocity);
    return ApplyWindow(s, velocity, window.coefficients, normal_x, normal_z,
                       window.radius_x, window.radius_z, smooth_slowness);
}
