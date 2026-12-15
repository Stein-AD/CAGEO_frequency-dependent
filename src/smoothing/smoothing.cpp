#include "smoothing.hpp"
#include "Fresnel_smoothing/Fresnel_smoothing_2d.hpp"
#include "Lomax_smoothing/Lomax_smoothing_2d.hpp"
#include "Gaussian_smoothing/Gaussian_smoothing.hpp"
#include "../config_parser/config_parser.hpp"

#include <eikonal/fmm_solver.hpp>
#include <highfive/H5File.hpp>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
std::vector<float> ReadVelocity(const std::filesystem::path& path, int count, bool is_3d)
{
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    if (!input)
        throw std::runtime_error("Cannot open velocity file: " + path.string());
    const std::streamsize bytes = count * sizeof(float);
    if (input.tellg() != bytes)
    {
        std::string shape = "nx * nz";
        if (is_3d)
            shape = "nx * ny * nz";
        throw std::runtime_error("Velocity file must contain exactly " + shape + " float32 values: " + path.string());
    }
    std::vector<float> velocity(count);
    input.seekg(0);
    if (!input.read(reinterpret_cast<char*>(velocity.data()), bytes))
        throw std::runtime_error("Cannot read velocity file: " + path.string());
    for (float value : velocity)
        if (!(value > 0) || !std::isfinite(value))
            throw std::runtime_error("Velocity values must be positive and finite");
    return velocity;
}

std::vector<float> CalculateTimes(const eikonal::Grid3D& grid, const Settings& s,
                                const std::vector<float>& velocity)
{
    std::vector<float> slowness(velocity.size());
    const int count = static_cast<int>(velocity.size());
    for (int i = 0; i < count; ++i)
        slowness[i] = 1.0f / velocity[i];
    std::vector<float> times(velocity.size());
    const std::array<eikonal::PointSource3D, 1> sources = {{{s.x, s.y, s.z, 0.0f}}};
    eikonal::DirtyNastyFmm solver(eikonal::EikonalScheme::finite_difference_second_order);
    solver.solve_slowness(grid, slowness, sources, times);
    for (float time : times)
        if (!std::isfinite(time))
            throw std::runtime_error("Eikonal traveltime calculation produced non-finite values");
    return times;
}

// Differentiate towards the source with second-order one-sided differences.
// At boundaries use only available neighbours.
float Derivative(const std::vector<float>& times, int index, int coordinate,
                 int count, int stride, float step, int source_node)
{
    if (count == 1)
        return 0.0f;
    if (coordinate < source_node && coordinate < count - 2)
        return (-3 * times[index] + 4 * times[index + stride] - times[index + 2 * stride]) / (2 * step);
    if (coordinate > source_node && coordinate >= 2)
        return (3 * times[index] - 4 * times[index - stride] + times[index - 2 * stride]) / (2 * step);
    if (coordinate == 0)
        return (times[index + stride] - times[index]) / step;
    if (coordinate == count - 1)
        return (times[index] - times[index - stride]) / step;
    return (times[index + stride] - times[index - stride]) / (2 * step);
}

void CalculateNormals(const Settings& s, smoothing::Model& model)
{
    const std::vector<float> times = CalculateTimes(model.grid, s, model.velocity);
    model.normal_x.resize(times.size());
    model.normal_z.resize(times.size());
    // Truncate the source coordinates once, after converting them to grid units.
    const int source_x = static_cast<int>((s.x - s.fx) / s.dx);
    const int source_z = static_cast<int>((s.z - s.fz) / s.dz);
    for (int ix = 0; ix < s.nx; ++ix)
        for (int iz = 0; iz < s.nz; ++iz)
        {
            if (s.x == s.fx + ix * s.dx && s.z == s.fz + iz * s.dz)
                continue;
            const int index = ix * s.nz + iz;
            const float gx = Derivative(times, index, ix, s.nx, s.nz, s.dx, source_x);
            const float gz = Derivative(times, index, iz, s.nz, 1, s.dz, source_z);
            const float norm = std::hypot(gx, gz);
            if (!std::isfinite(norm))
                throw std::runtime_error("Non-finite traveltime gradient");
            if (norm > 0)
            {
                model.normal_x[index] = gx / norm;
                model.normal_z[index] = gz / norm;
            }
        }
}

void WriteArray(HighFive::Group& group, const std::string& name, const Settings& s,
                const std::vector<float>& data)
{
    std::vector<std::size_t> shape;
    shape.push_back(s.nx);
    if (s.ny > 1)
        shape.push_back(s.ny);
    shape.push_back(s.nz);
    HighFive::DataSet dataset = group.createDataSet<float>(name, HighFive::DataSpace(shape));
    dataset.write_raw(data.data());
}

void WriteGaussianWindow(HighFive::File& file, const gaussian::Window& window)
{
    file.createAttribute("sigma_x", window.sigma_x);
    file.createAttribute("sigma_y", window.sigma_y);
    file.createAttribute("sigma_z", window.sigma_z);
    if (window.radius_x >= 0)
    {
        file.createAttribute("gaussian_window_mode", std::string("fresnel_width"));
        file.createAttribute("radius_x", window.radius_x);
        file.createAttribute("radius_y", window.radius_y);
        file.createAttribute("radius_z", window.radius_z);
    }
}
} // namespace

smoothing::Model smoothing::ReadModel(const Settings& s, const std::filesystem::path& velocity_path)
{
    const bool need_normals = s.smooth_Lomax || s.smooth_Fresnel_velocity || s.smooth_Fresnel_slowness;
    if (need_normals && s.ny != 1)
        throw std::runtime_error("Lomax and Fresnel require a 2D x/z model (ny must be 1)");

    // All model indices, including the solver's, must fit in an int.
    if (s.nx > std::numeric_limits<int>::max() / s.ny / s.nz)
        throw std::runtime_error("Grid is too large for the eikonal solver");
    if (s.x < s.fx || s.x > s.fx + (s.nx - 1) * s.dx ||
        s.z < s.fz || s.z > s.fz + (s.nz - 1) * s.dz ||
        s.y < 0 || s.y > (s.ny - 1) * s.dy)
        throw std::runtime_error("The source must lie inside the grid");

    Model model;
    model.grid = {s.nx, s.ny, s.nz, s.dx, s.dy, s.dz, s.fx, 0, s.fz};
    model.velocity = ReadVelocity(velocity_path, s.nx * s.ny * s.nz, s.ny > 1);
    if (need_normals)
        CalculateNormals(s, model);
    return model;
}

void smoothing::Run(const Settings& s, const Model& model, const Method& method, HighFive::File& file)
{
    std::vector<float> smoothed;
    if (method.algorithm == Algorithm::Gaussian)
    {
        const gaussian::Window window = gaussian::MakeWindow(s, model.velocity);
        smoothed = gaussian::smooth(s, model.velocity, window, method.smooth_slowness);
        WriteGaussianWindow(file, window);
    }
    else if (method.algorithm == Algorithm::Fresnel)
    {
        smoothed = fresnel::smooth_2d(s, s.freq, model.velocity, model.normal_x, model.normal_z,
                                      method.smooth_slowness);
        file.createAttribute("alpha_mode", std::string("smoothed_alpha"));
    }
    else
    {
        smoothed = lomax::smooth_along_wavefront_2d(s, s.freq, model.velocity, model.normal_x, model.normal_z);
    }

    const std::vector<float> smoothed_times = CalculateTimes(model.grid, s, smoothed);
    HighFive::Group group = file.getGroup("/");
    if (method.algorithm != Algorithm::Lomax)
    {
        std::string quantity = "velocity";
        if (method.smooth_slowness)
            quantity = "slowness";
        group.createAttribute("smoothing_quantity", quantity);
    }
    std::string axes = "x,z";
    if (s.ny > 1)
        axes = "x,y,z";
    group.createAttribute("method", method.name);
    group.createAttribute("eikonal_solver", std::string("eikonal::DirtyNastyFmm"));
    group.createAttribute("eikonal_scheme", std::string("finite_difference_second_order"));
    group.createAttribute("axis_order", axes);
    group.createAttribute("frequency", s.freq);
    WriteArray(group, "velocity", s, smoothed);
    WriteArray(group, "traveltime", s, smoothed_times);
    std::cout << method.name << ": frequency " << s.freq << " Hz\n";
}
