#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <eikonal/fmm_solver.hpp>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <omp.h>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

[[nodiscard]] std::string_view environment_value(const char* name) {
    const char* const value = std::getenv(name);
    return value == nullptr ? "not set" : value;
}

[[nodiscard]] std::vector<float> make_slowness_squared(const eikonal::Grid2D& grid) {
    std::vector<float> result(grid.size());
    for (int ix = 0; ix < grid.nx; ++ix) {
        for (int iz = 0; iz < grid.nz; ++iz) {
            const float z = grid.z0 + (static_cast<float>(iz) * grid.dz);
            const float velocity = 1600.0F + (1.1F * z);
            result[grid.column_major_index(ix, iz)] = 1.0F / (velocity * velocity);
        }
    }
    return result;
}

[[nodiscard]] std::vector<eikonal::PointSource2D> make_sources(const eikonal::Grid2D& grid,
                                                               int count) {
    std::vector<eikonal::PointSource2D> result;
    result.reserve(static_cast<std::size_t>(count));
    for (int index = 0; index < count; ++index) {
        const float fraction = static_cast<float>(index + 1) / static_cast<float>(count + 1);
        result.push_back({.x = grid.x0 + (fraction * static_cast<float>(grid.nx - 1) * grid.dx),
                          .z = grid.z0 + 50.0F});
    }
    return result;
}

void solve_sequential(const eikonal::Grid2D& grid, std::span<const float> slowness_squared,
                      std::span<const eikonal::PointSource2D> sources,
                      std::span<float> all_traveltimes) {
    eikonal::DirtyNastyFmm solver(eikonal::EikonalScheme::finite_difference_second_order);
    for (std::size_t source_index = 0; source_index < sources.size(); ++source_index) {
        const std::span output = all_traveltimes.subspan(source_index * grid.size(), grid.size());
        solver.solve(grid, slowness_squared, sources.subspan(source_index, 1), output);
    }
}

void solve_parallel(const eikonal::Grid2D& grid, std::span<const float> slowness_squared,
                    std::span<const eikonal::PointSource2D> sources,
                    std::span<float> all_traveltimes) {
    std::exception_ptr error;

#pragma omp parallel shared(error)
    {
        eikonal::DirtyNastyFmm solver(eikonal::EikonalScheme::finite_difference_second_order);

#pragma omp for schedule(static)
        for (int source_index = 0; source_index < static_cast<int>(sources.size());
             ++source_index) {
            try {
                const std::span output = all_traveltimes.subspan(
                    static_cast<std::size_t>(source_index) * grid.size(), grid.size());
                solver.solve(grid, slowness_squared,
                             sources.subspan(static_cast<std::size_t>(source_index), 1), output);
            } catch (...) {
#pragma omp critical(eikonal_parallel_error)
                {
                    if (error == nullptr) {
                        error = std::current_exception();
                    }
                }
            }
        }
    }

    if (error != nullptr) {
        std::rethrow_exception(error);
    }
}

[[nodiscard]] double elapsed_seconds(Clock::time_point begin, Clock::time_point end) {
    return std::chrono::duration<double>(end - begin).count();
}

} // namespace

int main() {
    try {
        const eikonal::Grid2D grid{.nx = 1001, .nz = 301, .dx = 10.0F, .dz = 10.0F};
        constexpr int kSourceCount = 24;
        const std::vector<float> slowness_squared = make_slowness_squared(grid);
        const std::vector<eikonal::PointSource2D> sources = make_sources(grid, kSourceCount);
        std::vector<float> sequential(grid.size() * sources.size());
        std::vector<float> parallel(grid.size() * sources.size());

        const Clock::time_point sequential_begin = Clock::now();
        solve_sequential(grid, slowness_squared, sources, sequential);
        const Clock::time_point sequential_end = Clock::now();

        const Clock::time_point parallel_begin = Clock::now();
        solve_parallel(grid, slowness_squared, sources, parallel);
        const Clock::time_point parallel_end = Clock::now();

        float maximum_difference = 0.0F;
        for (std::size_t index = 0; index < sequential.size(); ++index) {
            if (!std::isfinite(sequential[index]) || !std::isfinite(parallel[index])) {
                throw std::runtime_error("A solve produced a non-finite traveltime");
            }
            maximum_difference =
                std::max(maximum_difference, std::abs(sequential[index] - parallel[index]));
        }
        if (maximum_difference != 0.0F) {
            throw std::runtime_error("Parallel fields differ from sequential fields");
        }

        const double sequential_time = elapsed_seconds(sequential_begin, sequential_end);
        const double parallel_time = elapsed_seconds(parallel_begin, parallel_end);
        const double output_mebibytes =
            static_cast<double>(parallel.size() * sizeof(float)) / (1024.0 * 1024.0);

        std::cout << std::fixed << std::setprecision(3) << "sources=" << sources.size()
                  << ", cells_per_source=" << grid.size() << ", threads=" << omp_get_max_threads()
                  << '\n'
                  << "OMP_PLACES=" << environment_value("OMP_PLACES")
                  << ", OMP_PROC_BIND=" << environment_value("OMP_PROC_BIND") << '\n'
                  << "output_memory=" << output_mebibytes << " MiB per result set\n"
                  << "sequential=" << sequential_time << " s, parallel=" << parallel_time
                  << " s, speedup=" << (sequential_time / parallel_time) << "x\n"
                  << "max_abs_difference=" << maximum_difference << '\n';
    } catch (const std::exception& error) {
        std::cerr << "parallel source example failed: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
