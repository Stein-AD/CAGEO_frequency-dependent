#include "config_parser.hpp"

#include <cmath>
#include <fstream>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace
{
using Section = std::map<std::string, std::string>;
using Ini = std::map<std::string, Section>;

std::string Trim(const std::string& text)
{
    const std::size_t first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

Ini ReadIni(const std::string& path)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot open config file: " + path);

    Ini ini;
    std::string section, line;
    int line_number = 0;
    while (std::getline(input, line))
    {
        ++line_number;
        // Accept a UTF-8 BOM, including files saved by Windows editors.
        if (line_number == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0)
            line.erase(0, 3);
        const std::size_t comment = line.find_first_of(";#");
        line = Trim(line.substr(0, comment));
        if (line.empty())
            continue;

        const std::string location = path + ":" + std::to_string(line_number) + ": ";
        if (line.front() == '[' && line.back() == ']')
        {
            section = Trim(line.substr(1, line.size() - 2));
            if (section != "INPUT" && section != "OUTPUT")
                throw std::runtime_error(location + "Unknown section [" + section + "]");
            continue;
        }
        const std::size_t equals = line.find('=');
        if (section.empty() || equals == std::string::npos)
            throw std::runtime_error(location + "Expected key=value inside [INPUT] or [OUTPUT]");
        const std::string key = Trim(line.substr(0, equals));
        const std::string value = Trim(line.substr(equals + 1));
        if (key.empty() || value.empty())
            throw std::runtime_error(location + "Empty parameter name or value");
        if (!ini[section].emplace(key, value).second)
            throw std::runtime_error(location + "Duplicate parameter [" + section + "] " + key);
    }
    if (input.bad())
        throw std::runtime_error("Cannot read config file: " + path);
    return ini;
}

template <typename T>
void ReadValue(Section& values, const std::string& section, const std::string& key,
               T& output, bool required = true)
{
    const Section::iterator it = values.find(key);
    const std::string name = "[" + section + "] " + key;
    if (it == values.end())
    {
        if (required)
            throw std::runtime_error("Missing parameter " + name);
        return;
    }

    bool valid = true;
    if constexpr (std::is_same_v<T, std::string>)
        output = it->second;
    else if constexpr (std::is_same_v<T, bool>)
    {
        if (it->second == "true" || it->second == "1")
            output = true;
        else if (it->second == "false" || it->second == "0")
            output = false;
        else
            valid = false;
    }
    else
    {
        std::istringstream value(it->second);
        value.imbue(std::locale::classic());
        valid = static_cast<bool>(value >> output);
        value >> std::ws;
        valid = valid && value.eof();
        if constexpr (std::is_floating_point_v<T>)
            valid = valid && std::isfinite(output);
    }
    if (!valid)
        throw std::runtime_error("Invalid value for " + name + ": " + it->second);
    values.erase(it);
}

void Require(bool condition, const std::string& message)
{
    if (!condition)
        throw std::runtime_error(message);
}
} // namespace

void Settings::ReadParameters(const std::string& config_path)
{
    Ini ini = ReadIni(config_path);
    Settings settings;
    Section& input = ini["INPUT"];
    Section& output = ini["OUTPUT"];

    ReadValue(input, "INPUT", "nx", settings.nx);
    ReadValue(input, "INPUT", "ny", settings.ny);
    ReadValue(input, "INPUT", "nz", settings.nz);
    ReadValue(input, "INPUT", "dx", settings.dx);
    ReadValue(input, "INPUT", "dy", settings.dy);
    ReadValue(input, "INPUT", "dz", settings.dz);
    ReadValue(input, "INPUT", "x", settings.x);
    ReadValue(input, "INPUT", "y", settings.y);
    ReadValue(input, "INPUT", "z", settings.z);
    ReadValue(input, "INPUT", "freq", settings.freq);
    ReadValue(input, "INPUT", "smooth_Lomax", settings.smooth_Lomax, false);
    ReadValue(input, "INPUT", "smooth_Gaussian_velocity", settings.smooth_Gaussian_velocity, false);
    ReadValue(input, "INPUT", "smooth_Gaussian_slowness", settings.smooth_Gaussian_slowness, false);
    ReadValue(input, "INPUT", "smooth_Fresnel_velocity", settings.smooth_Fresnel_velocity, false);
    ReadValue(input, "INPUT", "smooth_Fresnel_slowness", settings.smooth_Fresnel_slowness, false);
    ReadValue(input, "INPUT", "fz", settings.fz, false);
    ReadValue(input, "INPUT", "fx", settings.fx, false);
    ReadValue(input, "INPUT", "N_cp", settings.N_cp, false);
    ReadValue(input, "INPUT", "theta_max", settings.theta_max, false);
    ReadValue(input, "INPUT", "alpha", settings.alpha, false);
    ReadValue(input, "INPUT", "Kr", settings.Kr, false);
    ReadValue(input, "INPUT", "sigma_x", settings.sigma_x, false);
    ReadValue(input, "INPUT", "sigma_y", settings.sigma_y, false);
    ReadValue(input, "INPUT", "sigma_z", settings.sigma_z, false);
    ReadValue(input, "INPUT", "gaussian_match_fresnel_width", settings.gaussian_match_fresnel_width, false);
    ReadValue(input, "INPUT", "gaussian_replicate_edges", settings.gaussian_replicate_edges, false);
    ReadValue(input, "INPUT", "velFile", settings.velFile);

    if (!input.empty())
        throw std::runtime_error("Unknown parameter [INPUT] " + input.begin()->first);
    if (!output.empty())
        throw std::runtime_error("Unknown parameter [OUTPUT] " + output.begin()->first);

    Require(settings.nx > 0 && settings.ny > 0 && settings.nz > 0,
            "nx, ny, nz must be positive");
    Require(settings.dx > 0 && settings.dy > 0 && settings.dz > 0,
            "dx, dy, dz must be positive");
    Require(settings.freq > 0, "freq must be positive");
    if (settings.smooth_Lomax)
        Require(settings.N_cp > 0 && settings.theta_max > 0 && settings.alpha > 0,
                "N_cp, theta_max, alpha must be positive");
    const bool use_gaussian = settings.smooth_Gaussian_velocity || settings.smooth_Gaussian_slowness;
    const bool use_fresnel = settings.smooth_Fresnel_velocity || settings.smooth_Fresnel_slowness;
    if (use_fresnel)
        Require(settings.Kr > 0, "Kr must be positive for Fresnel smoothing");
    if (use_gaussian)
    {
        if (settings.gaussian_match_fresnel_width)
            Require(settings.ny == 1, "gaussian_match_fresnel_width requires ny = 1");
        else
            Require(settings.sigma_x > 0 && settings.sigma_y > 0 && settings.sigma_z > 0,
                    "sigma_x, sigma_y, sigma_z must be positive");
    }

    *this = settings;
}
