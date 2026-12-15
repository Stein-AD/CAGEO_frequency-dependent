#include "config_parser/config_parser.hpp"
#include "smoothing/smoothing.hpp"

#include <highfive/H5File.hpp>

#include <chrono>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace
{
void WriteSettings(HighFive::File& file, const Settings& settings)
{
    HighFive::Group group = file.createGroup("settings");
    group.createAttribute("nx", settings.nx);
    group.createAttribute("ny", settings.ny);
    group.createAttribute("nz", settings.nz);
    group.createAttribute("dx", settings.dx);
    group.createAttribute("dy", settings.dy);
    group.createAttribute("dz", settings.dz);
    group.createAttribute("x", settings.x);
    group.createAttribute("y", settings.y);
    group.createAttribute("z", settings.z);
    group.createAttribute("freq", settings.freq);
    group.createAttribute("smooth_Lomax", static_cast<int>(settings.smooth_Lomax));
    group.createAttribute("smooth_Gaussian_velocity", static_cast<int>(settings.smooth_Gaussian_velocity));
    group.createAttribute("smooth_Gaussian_slowness", static_cast<int>(settings.smooth_Gaussian_slowness));
    group.createAttribute("smooth_Fresnel_velocity", static_cast<int>(settings.smooth_Fresnel_velocity));
    group.createAttribute("smooth_Fresnel_slowness", static_cast<int>(settings.smooth_Fresnel_slowness));
    group.createAttribute("fz", settings.fz);
    group.createAttribute("fx", settings.fx);
    group.createAttribute("N_cp", settings.N_cp);
    group.createAttribute("theta_max", settings.theta_max);
    group.createAttribute("alpha", settings.alpha);
    group.createAttribute("Kr", settings.Kr);
    group.createAttribute("sigma_x", settings.sigma_x);
    group.createAttribute("sigma_y", settings.sigma_y);
    group.createAttribute("sigma_z", settings.sigma_z);
    group.createAttribute("gaussian_match_fresnel_width", static_cast<int>(settings.gaussian_match_fresnel_width));
    group.createAttribute("gaussian_replicate_edges", static_cast<int>(settings.gaussian_replicate_edges));
    group.createAttribute("velFile", settings.velFile);
}

std::vector<smoothing::Method> SelectedMethods(const Settings& s)
{
    using smoothing::Algorithm;
    std::vector<smoothing::Method> methods;
    if (s.smooth_Lomax)
        methods.push_back({Algorithm::Lomax, "Lomax"});
    if (s.smooth_Gaussian_velocity)
        methods.push_back({Algorithm::Gaussian, "Gaussian_velocity"});
    if (s.smooth_Gaussian_slowness)
        methods.push_back({Algorithm::Gaussian, "Gaussian_slowness", true});
    if (s.smooth_Fresnel_velocity)
        methods.push_back({Algorithm::Fresnel, "Fresnel_velocity"});
    if (s.smooth_Fresnel_slowness)
        methods.push_back({Algorithm::Fresnel, "Fresnel_slowness", true});
    return methods;
}

void WriteResult(const smoothing::Method& method, const Settings& settings,
                 const smoothing::Model& model, const std::filesystem::path& output_path)
{
    bool created = false;
    try
    {
        HighFive::File file(output_path.string(), HighFive::File::Excl);
        created = true;
        WriteSettings(file, settings);
        smoothing::Run(settings, model, method, file); // Run smoothing here
        file.flush();
    }
    catch (...)
    {
        // Only remove a file created by this call, after HDF5 has closed it.
        if (created)
        {
            std::error_code ignored;
            std::filesystem::remove(output_path, ignored);
        }
        throw;
    }
    std::cout << "Results written to: " << output_path.generic_string() << '\n';
}
} // namespace

int main(int argc, char* argv[])
{
    if (argc != 2)
    {
        std::cerr << "Usage: .../frequency_dependent_smoothing.exe .../config.ini\n";
        return 1;
    }

    try
    {
        const std::filesystem::path config_path = argv[1];
        Settings settings;
        settings.ReadParameters(config_path.string());

        std::cout << "Config: " << config_path.generic_string() << '\n'
                  << "Grid: " << settings.nx << " x " << settings.ny << " x " << settings.nz << '\n';
        const std::vector<smoothing::Method> methods = SelectedMethods(settings);
        if (methods.empty())
        {
            std::cout << "No smoothing methods enabled; no output files created.\n";
            return 0;
        }
        const std::filesystem::path directory = config_path.parent_path();
        const std::filesystem::path output_directory = directory / "output";
        for (const smoothing::Method& method : methods)
        {
            const std::filesystem::path path = output_directory / (method.name + "_result.h5");
            if (std::filesystem::exists(path))
                throw std::runtime_error("Output file already exists: " + path.string());
        }

        const smoothing::Model model = smoothing::ReadModel(settings, directory / settings.velFile);
        std::filesystem::create_directories(output_directory);
        for (const smoothing::Method& method : methods)
        {
            using Clock = std::chrono::steady_clock;
            const Clock::time_point start = Clock::now();
            WriteResult(method, settings, model, output_directory / (method.name + "_result.h5")); // Run smoothing here
            const std::chrono::duration<float> elapsed = Clock::now() - start;
            std::cout << method.name << ": elapsed " << elapsed.count() << " s\n";
        }
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
