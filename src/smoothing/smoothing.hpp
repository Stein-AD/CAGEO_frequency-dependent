#pragma once

#include <eikonal/grid3d.hpp>

#include <filesystem>
#include <string>
#include <vector>

struct Settings;
namespace HighFive { class File; }

namespace smoothing
{
enum class Algorithm { Lomax, Gaussian, Fresnel };

struct Method
{
    Algorithm algorithm;
    std::string name;
    bool smooth_slowness = false;
};

struct Model
{
    eikonal::Grid3D grid;
    std::vector<float> velocity;
    std::vector<float> normal_x, normal_z;
};

Model ReadModel(const Settings& settings, const std::filesystem::path& velocity_path);
void Run(const Settings& settings, const Model& model, const Method& method, HighFive::File& file);
}
