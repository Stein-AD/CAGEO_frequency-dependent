#pragma once

#include <string>

struct Settings
{
    void ReadParameters(const std::string& config_path);

    // [INPUT]: grid and source coordinates.
    int nx = 0;
    int ny = 0;
    int nz = 0;
    float dx = 0.0f;
    float dy = 0.0f;
    float dz = 0.0f;
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;

    // Frequency-dependent smoothing.
    float freq = 0.0f;
    bool smooth_Lomax = false;
    bool smooth_Gaussian_velocity = false;
    bool smooth_Gaussian_slowness = false;
    bool smooth_Fresnel_velocity = false;
    bool smooth_Fresnel_slowness = false;

    // Lomax parameters.
    float fz = 0.0f;
    float fx = 0.0f;
    int N_cp = 20;
    float theta_max = 0.5f;
    float alpha = 0.75f;

    // Fresnel Gaussian window parameters.
    float Kr = 4.0f;

    // Ordinary Gaussian standard deviations, in grid samples.
    float sigma_x = 1.0f;
    float sigma_y = 1.0f;
    float sigma_z = 1.0f;

    // Match the Gaussian width and cutoff to the Fresnel window (2D only).
    bool gaussian_match_fresnel_width = false;
    // true: repeat the nearest edge value; false: reflect at the boundary.
    bool gaussian_replicate_edges = false;

    std::string velFile;
};
