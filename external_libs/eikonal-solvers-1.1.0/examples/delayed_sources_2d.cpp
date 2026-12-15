#include <algorithm>
#include <array>
#include <cmath>
#include <eikonal/fmm_solver.hpp>
#include <iostream>
#include <limits>
#include <vector>

int main() {
    const eikonal::Grid2D grid{.nx = 101, .nz = 81, .dx = 10, .dz = 10};
    constexpr float velocity = 2000;
    const std::vector<float> slowness(grid.size(), 1.0F / velocity);
    const std::array sources{eikonal::PointSource2D{.x = 200, .z = 400, .time = 0.05F},
                             eikonal::PointSource2D{.x = 800, .z = 400, .time = 0.5F}};
    std::vector<float> times(grid.size());
    auto solver = eikonal::make_eikonal_solver();
    solver->solve_slowness(grid, slowness, sources, times);
    float max_error = 0;
    double squared_error = 0;
    for (int ix = 0; ix < grid.nx; ++ix) {
        for (int iz = 0; iz < grid.nz; ++iz) {
            float exact = std::numeric_limits<float>::infinity();
            for (const auto& source : sources) {
                const float delta_x = (static_cast<float>(ix) * grid.dx) - source.x;
                const float delta_z = (static_cast<float>(iz) * grid.dz) - source.z;
                exact = std::min(exact, source.time + (std::hypot(delta_x, delta_z) / velocity));
            }
            const float value = times[grid.column_major_index(ix, iz)];
            if (!std::isfinite(value)) {
                return 1;
            }
            const float error = std::abs(value - exact);
            max_error = std::max(max_error, error);
            squared_error += static_cast<double>(error) * error;
        }
    }
    std::cout << "max error: " << max_error
              << " s, RMS error: " << std::sqrt(squared_error / static_cast<double>(grid.size()))
              << " s\n"
              << "arrival at the late source: " << times[grid.column_major_index(80, 40)]
              << " s (activation: 0.5 s)\n";
    return max_error < 0.01F ? 0 : 1;
}
