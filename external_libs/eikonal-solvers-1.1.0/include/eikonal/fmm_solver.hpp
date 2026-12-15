#pragma once

#include <cstdint>
#include <eikonal/grid2d.hpp>
#include <eikonal/grid3d.hpp>
#include <eikonal/source.hpp>
#include <memory>
#include <span>

namespace eikonal {

enum class EikonalScheme : std::uint8_t {
    finite_difference_first_order,
    finite_difference_second_order,
    compact_differences,
};

class EikonalSolver {
public:
    explicit EikonalSolver(EikonalScheme scheme = EikonalScheme::finite_difference_second_order);
    virtual ~EikonalSolver() = default;

    EikonalSolver(const EikonalSolver&) = delete;
    EikonalSolver& operator=(const EikonalSolver&) = delete;
    EikonalSolver(EikonalSolver&&) = delete;
    EikonalSolver& operator=(EikonalSolver&&) = delete;

    void set_scheme(EikonalScheme scheme);

    [[nodiscard]] EikonalScheme scheme() const {
        return scheme_;
    }

    virtual void solve(const Grid2D& grid, std::span<const float> slowness_squared,
                       std::span<const PointSource2D> sources, std::span<float> traveltime) = 0;
    virtual void solve(const Grid3D& grid, std::span<const float> slowness_squared,
                       std::span<const PointSource3D> sources, std::span<float> traveltime) = 0;

    virtual void solve_slowness(const Grid2D& grid, std::span<const float> slowness,
                                std::span<const PointSource2D> sources,
                                std::span<float> traveltime);
    virtual void solve_slowness(const Grid3D& grid, std::span<const float> slowness,
                                std::span<const PointSource3D> sources,
                                std::span<float> traveltime);

private:
    EikonalScheme scheme_ = EikonalScheme::finite_difference_second_order;
};

class DirtyNastyFmm final : public EikonalSolver {
public:
    using EikonalSolver::EikonalSolver;

    void solve(const Grid2D& grid, std::span<const float> slowness_squared,
               std::span<const PointSource2D> sources, std::span<float> traveltime) override;
    void solve(const Grid3D& grid, std::span<const float> slowness_squared,
               std::span<const PointSource3D> sources, std::span<float> traveltime) override;
    void solve_slowness(const Grid2D& grid, std::span<const float> slowness,
                        std::span<const PointSource2D> sources,
                        std::span<float> traveltime) override;
    void solve_slowness(const Grid3D& grid, std::span<const float> slowness,
                        std::span<const PointSource3D> sources,
                        std::span<float> traveltime) override;

private:
    static void solve_first_order(const Grid2D& grid, std::span<const float> slowness_squared,
                                  std::span<const PointSource2D> sources,
                                  std::span<float> traveltime);

    static void solve_second_order(const Grid2D& grid, std::span<const float> slowness_squared,
                                   std::span<const PointSource2D> sources,
                                   std::span<float> traveltime);

    static void solve_compact_differences(const Grid2D& grid,
                                          std::span<const float> slowness_squared,
                                          std::span<const PointSource2D> sources,
                                          std::span<float> traveltime);

    static void solve_first_order_3d(const Grid3D& grid, std::span<const float> slowness_squared,
                                     std::span<const PointSource3D> sources,
                                     std::span<float> traveltime);

    static void solve_second_order_3d(const Grid3D& grid, std::span<const float> slowness_squared,
                                      std::span<const PointSource3D> sources,
                                      std::span<float> traveltime);

    static void solve_compact_differences_3d(const Grid3D& grid,
                                             std::span<const float> slowness_squared,
                                             std::span<const PointSource3D> sources,
                                             std::span<float> traveltime);

    static void solve_compact_differences_3d_slowness(const Grid3D& grid,
                                                      std::span<const float> slowness,
                                                      std::span<const PointSource3D> sources,
                                                      std::span<float> traveltime);
};

class StrictFmm final : public EikonalSolver {
public:
    using EikonalSolver::EikonalSolver;

    void solve(const Grid2D& grid, std::span<const float> slowness_squared,
               std::span<const PointSource2D> sources, std::span<float> traveltime) override;
    void solve(const Grid3D& grid, std::span<const float> slowness_squared,
               std::span<const PointSource3D> sources, std::span<float> traveltime) override;
};

enum class EikonalSolverKind : std::uint8_t {
    dirty_nasty,
    strict,
};

struct EikonalSolverOptions {
    EikonalSolverKind kind = EikonalSolverKind::dirty_nasty;
    EikonalScheme scheme = EikonalScheme::finite_difference_second_order;
};

[[nodiscard]] std::unique_ptr<EikonalSolver> make_eikonal_solver(EikonalSolverOptions options = {});

} // namespace eikonal
