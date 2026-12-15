#include "Gaussian_smoothing.hpp"
#include "gaussian_smoothing_3d.hpp"
#include "../../config_parser/config_parser.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
float Reciprocal(float value)
{
    const float reciprocal = 1.0f / value;
    if (!(reciprocal > 0) || !std::isfinite(reciprocal))
        throw std::runtime_error("Gaussian velocity/slowness reciprocal is outside float32 range");
    return reciprocal;
}

float SigmaInSamples(float sigma, float spacing)
{
    const float samples = sigma / spacing;
    if (samples <= 0 || !std::isfinite(samples))
        throw std::runtime_error("Matched Gaussian sigma is outside float32 range");
    return samples;
}

int RadiusInSamples(float halfwidth, float spacing)
{
    const float radius = std::floor(halfwidth / spacing) + 1;
    if (!std::isfinite(radius) || radius >= (std::numeric_limits<int>::max() - 1) / 2)
        throw std::runtime_error("Gaussian window is too large; increase frequency or grid spacing");
    return static_cast<int>(radius);
}
} // namespace

gaussian::Window gaussian::MakeWindow(const Settings& s, const std::vector<float>& velocity)
{
    if (!s.gaussian_match_fresnel_width)
        return {s.sigma_x, s.sigma_y, s.sigma_z, -1, -1, -1};

    const float maximum_velocity = *std::max_element(velocity.begin(), velocity.end());
    const float halfwidth = maximum_velocity / (2.0f * s.freq);
    const float sigma = maximum_velocity / (std::sqrt(8.0f) * s.freq);
    return {SigmaInSamples(sigma, s.dx), SigmaInSamples(sigma, s.dy), SigmaInSamples(sigma, s.dz),
            RadiusInSamples(halfwidth, s.dx), 0, RadiusInSamples(halfwidth, s.dz)};
}

std::vector<float> gaussian::smooth(const Settings& s, const std::vector<float>& velocity,
                                    const Window& window, bool smooth_slowness)
{
    std::vector<float> output(velocity.size());
    const float* input = velocity.data();
    if (smooth_slowness)
    {
        std::transform(velocity.begin(), velocity.end(), output.begin(), Reciprocal);
        input = output.data();
    }

    Gauss::GaussianFilter3D(input, s.nx, s.ny, s.nz,
                            s.nx > 1, s.ny > 1, s.nz > 1,
                            window.sigma_x, window.sigma_y, window.sigma_z, output.data(),
                            0, 0, 0, 4.0f, window.radius_x, window.radius_y, window.radius_z,
                            s.gaussian_replicate_edges);
    if (smooth_slowness)
        for (float& value : output)
            value = Reciprocal(value);
    return output;
}
