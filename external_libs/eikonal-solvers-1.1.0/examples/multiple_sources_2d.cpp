#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <eikonal/fmm_solver.hpp>
#include <iostream>
#include <span>
#include <vector>

namespace {

constexpr float kVelocityAtSurface = 1500.0F;
constexpr float kVelocityGradient = 1.5F;

eikonal::Grid2D make_grid() {
    return {.nx = 4001, .nz = 301, .dx = 1.0F, .dz = 1000.0F / 300.0F};
}

std::vector<float> make_slowness_squared(const eikonal::Grid2D& grid) {
    std::vector<float> result(grid.size());
    for (int ix = 0; ix < grid.nx; ++ix) {
        for (int iz = 0; iz < grid.nz; ++iz) {
            const float z = grid.z0 + (static_cast<float>(iz) * grid.dz);
            const float velocity = kVelocityAtSurface + (kVelocityGradient * z);
            result[grid.column_major_index(ix, iz)] = 1.0F / (velocity * velocity);
        }
    }
    return result;
}

float analytic_traveltime(float x, float z, const eikonal::PointSource2D& source) {
    const float velocity = kVelocityAtSurface + (kVelocityGradient * z);
    const float source_velocity = kVelocityAtSurface + (kVelocityGradient * source.z);
    const float dx = x - source.x;
    const float dz = z - source.z;
    const float argument =
        1.0F + ((kVelocityGradient * kVelocityGradient * ((dx * dx) + (dz * dz))) /
                (2.0F * velocity * source_velocity));
    return std::acosh(argument) / kVelocityGradient;
}

void print_error(const eikonal::Grid2D& grid, std::span<const float> traveltime,
                 const eikonal::PointSource2D& source) {
    double squared_error_sum = 0.0;
    float max_error = 0.0F;
    float max_exact_time = 0.0F;
    for (int ix = 0; ix < grid.nx; ++ix) {
        for (int iz = 0; iz < grid.nz; ++iz) {
            const float x = grid.x0 + (static_cast<float>(ix) * grid.dx);
            const float z = grid.z0 + (static_cast<float>(iz) * grid.dz);
            const float exact_time = analytic_traveltime(x, z, source);
            const float error = std::abs(traveltime[grid.column_major_index(ix, iz)] - exact_time);
            max_error = std::max(max_error, error);
            max_exact_time = std::max(max_exact_time, exact_time);
            squared_error_sum += static_cast<double>(error) * error;
        }
    }
    const double relative_max_error = 100.0 * static_cast<double>(max_error) / max_exact_time;
    std::cout << "  maximum exact time: " << max_exact_time << " s\n";
    std::cout << "  max absolute error: " << max_error << " s (" << relative_max_error << " %)\n";
    std::cout << "  RMS error: " << std::sqrt(squared_error_sum / static_cast<double>(grid.size()))
              << " s\n";
}

} // namespace

int main() {
    const eikonal::Grid2D grid = make_grid();
    const std::vector<float> slowness_squared = make_slowness_squared(grid);
    const std::array sources{eikonal::PointSource2D{.x = 1000.0F, .z = 250.0F},
                             eikonal::PointSource2D{.x = 2000.0F, .z = 500.0F},
                             eikonal::PointSource2D{.x = 3000.0F, .z = 750.0F}};
    std::vector<float> traveltime(grid.size());
    auto solver = eikonal::make_eikonal_solver(
        {.scheme = eikonal::EikonalScheme::finite_difference_second_order});

    std::cout << "Multiple independent 2D solves on one gradient model\n";
    std::cout << "solver: DirtyNastyFmm, scheme: finite_difference_second_order\n";
    std::cout << "grid nodes: " << grid.nx << " x " << grid.nz << " (" << grid.size()
              << " cells)\n";
    std::cout << "spacing: dx=" << grid.dx << " m, dz=" << grid.dz << " m\n";
    std::cout << "origin: x0=" << grid.x0 << " m, z0=" << grid.z0 << " m\n";
    std::cout << "extent: " << (grid.nx - 1) * grid.dx << " m x " << (grid.nz - 1) * grid.dz
              << " m\n";
    for (std::size_t i = 0; i < sources.size(); ++i) {
        const std::array one_source{sources[i]};
        const auto begin = std::chrono::steady_clock::now();
        solver->solve(grid, slowness_squared, one_source, traveltime);
        const auto end = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(end - begin).count();

        std::cout << "source " << (i + 1) << " at (" << sources[i].x << ", " << sources[i].z
                  << ") m: " << seconds << " s\n";
        print_error(grid, traveltime, sources[i]);
    }
}
