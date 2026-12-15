#include <algorithm>
#include <chrono>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <iostream>
#include <span>
#include <vector>

namespace {

constexpr float kVelocity = 2000.0F;

eikonal::Grid3D make_grid() {
    return {.nx = 401, .ny = 401, .nz = 201, .dx = 20.0F, .dy = 20.0F, .dz = 20.0F};
}

std::vector<float> make_slowness_squared(const eikonal::Grid3D& grid) {
    return std::vector<float>(grid.size(), 1.0F / (kVelocity * kVelocity));
}

std::vector<eikonal::PointSource3D> make_sources() {
    return {{.x = 4000.0F, .y = 4000.0F, .z = 2000.0F}};
}

float analytic_traveltime(float x, float y, float z, const eikonal::PointSource3D& source) {
    const float dx = x - source.x;
    const float dy = y - source.y;
    const float dz = z - source.z;
    return std::sqrt((dx * dx) + (dy * dy) + (dz * dz)) / kVelocity;
}

void print_error(const eikonal::Grid3D& grid, std::span<const float> traveltime,
                 const eikonal::PointSource3D& source) {
    double squared_error_sum = 0.0;
    float max_error = 0.0F;
    float max_exact_time = 0.0F;
    for (int ix = 0; ix < grid.nx; ++ix) {
        for (int iy = 0; iy < grid.ny; ++iy) {
            for (int iz = 0; iz < grid.nz; ++iz) {
                const float x = grid.x0 + (static_cast<float>(ix) * grid.dx);
                const float y = grid.y0 + (static_cast<float>(iy) * grid.dy);
                const float z = grid.z0 + (static_cast<float>(iz) * grid.dz);
                const float exact_time = analytic_traveltime(x, y, z, source);
                const float error =
                    std::abs(traveltime[grid.column_major_index(ix, iy, iz)] - exact_time);
                max_error = std::max(max_error, error);
                max_exact_time = std::max(max_exact_time, exact_time);
                squared_error_sum += static_cast<double>(error) * error;
            }
        }
    }

    const double rms_error = std::sqrt(squared_error_sum / static_cast<double>(grid.size()));
    const double relative_max_error = 100.0 * static_cast<double>(max_error) / max_exact_time;
    std::cout << "maximum exact time: " << max_exact_time << " s\n";
    std::cout << "max absolute error: " << max_error << " s\n";
    std::cout << "relative max error: " << relative_max_error << " %\n";
    std::cout << "RMS error: " << rms_error << " s\n";
}

} // namespace

int main() {
    const eikonal::Grid3D grid = make_grid();
    const std::vector<float> slowness_squared = make_slowness_squared(grid);
    const std::vector<eikonal::PointSource3D> sources = make_sources();
    std::vector<float> traveltime(grid.size());
    auto solver = eikonal::make_eikonal_solver(
        {.scheme = eikonal::EikonalScheme::finite_difference_second_order});

    std::cout << "3D constant-velocity model\n";
    std::cout << "solver: DirtyNastyFmm, scheme: finite_difference_second_order\n";
    std::cout << "grid nodes: " << grid.nx << " x " << grid.ny << " x " << grid.nz << " ("
              << grid.size() << " cells)\n";
    std::cout << "spacing: dx=" << grid.dx << " m, dy=" << grid.dy << " m, dz=" << grid.dz
              << " m\n";
    std::cout << "origin: x0=" << grid.x0 << " m, y0=" << grid.y0 << " m, z0=" << grid.z0 << " m\n";
    std::cout << "extent: " << (grid.nx - 1) * grid.dx << " m x " << (grid.ny - 1) * grid.dy
              << " m x " << (grid.nz - 1) * grid.dz << " m\n";
    std::cout << "This example allocates several hundred MiB of memory.\n";

    const auto begin = std::chrono::steady_clock::now();
    solver->solve(grid, slowness_squared, sources, traveltime);
    const auto end = std::chrono::steady_clock::now();
    const double seconds = std::chrono::duration<double>(end - begin).count();
    std::cout << "solve time: " << seconds << " s\n";
    print_error(grid, traveltime, sources.front());
}
