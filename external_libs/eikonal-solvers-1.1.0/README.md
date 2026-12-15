# eikonal-solvers

`eikonal-solvers` is a C++20 library for solving the eikonal equation on regular 2D and 3D grids
with Fast Marching Method (FMM). Library version: `1.1.0`.
The code is distributed under the [MIT License](LICENSE).

The library has no runtime dependencies. Its default solver is `DirtyNastyFmm`, a fast bucket-based
method that may use non-accepted stencil candidates. `StrictFmm` is an accepted-only reference
implementation for validation and comparison.

## Requirements

- CMake 3.21 or newer;
- a C++20 compiler.

## Use as a subproject

Place this source tree in `third_party/eikonal-solvers` and link its exported target:

```cmake
add_subdirectory(third_party/eikonal-solvers)
target_link_libraries(my_application PRIVATE eikonal::eikonal)
```

## Build and install

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
cmake --install build --prefix install
```

A project using the installed package needs only:

```cmake
find_package(eikonal 1.1 CONFIG REQUIRED)
target_link_libraries(my_application PRIVATE eikonal::eikonal)
```

## Public API

Create one solver, then reuse it for independent calculations. The usual `solve` method accepts
the squared slowness field `s^2 = 1 / v^2`; `traveltime` is caller-owned output storage.

```cpp
#include <eikonal/fmm_solver.hpp>
#include <span>
#include <vector>

eikonal::Grid2D grid{.nx = 401, .nz = 301, .dx = 10.0F, .dz = 10.0F};
std::vector<float> slowness_squared(grid.size(), 1.0F / (2000.0F * 2000.0F));
std::vector<float> traveltime(grid.size());
const eikonal::PointSource2D source{.x = 2000.0F, .z = 1500.0F};

auto solver = eikonal::make_eikonal_solver({
    .kind = eikonal::EikonalSolverKind::dirty_nasty,
    .scheme = eikonal::EikonalScheme::finite_difference_second_order,
});
solver->solve(grid, slowness_squared, std::span{&source, 1}, traveltime);
```

`EikonalSolver` has `solve` overloads for `Grid2D`/`PointSource2D` and
`Grid3D`/`PointSource3D`. Both grids use column-major-like storage with `z` as the fastest axis:

```text
2D: index = iz + nz * ix
3D: index = iz + nz * (iy + ny * ix)
```

Point sources have an optional `time` field (default `0.0F`). It must be finite and nonnegative.
The result describes earliest arrivals from delayed sources; a later source can be overtaken by
an earlier front. These are initial candidates, not fixed boundary conditions. Existing callers
need to rebuild because the source structures have changed size.

All spans are used only for the duration of a call; the solver does not retain input or output
memory. Available schemes are first-order finite differences, second-order finite differences and
second-order compact differences. The default factory options select second-order finite
differences with `DirtyNastyFmm`.

The compact scheme needs slowness values at neighboring nodes. Prefer the explicit
`solve_slowness` overload when the application already has `s = 1 / v`:

```cpp
std::vector<float> slowness(grid.size(), 1.0F / 2000.0F);
solver->set_scheme(eikonal::EikonalScheme::compact_differences);
solver->solve_slowness(grid, slowness, std::span{&source, 1}, traveltime);
```

For compact differences, this avoids an internal `float` array used to convert `s^2` to `s`.
Compact differences support 2D and true 3D grids. Flat 3D grids with one dimension equal to `1`
use the corresponding specialized 2D path.

## CMake options

| Option | Default | Purpose |
|---|:---:|---|
| `EIKONAL_BUILD_PYTHON` | `OFF` | Build optional nanobind bindings. |
| `EIKONAL_BUILD_EXAMPLES` | `OFF` | Build the standalone examples. |
| `EIKONAL_BUILD_TESTS` | `OFF` | Build developer tests; requires GoogleTest. |
| `EIKONAL_BUILD_BENCHMARKS` | `OFF` | Build developer benchmarks; requires Google Benchmark. |
| `EIKONAL_BUILD_DIAGNOSTICS` | `OFF` | Build developer diagnostic executables. |
| `EIKONAL_ENABLE_COMPACT_DIAGNOSTICS` | `OFF` | Instrument compact updates in diagnostic builds. |
| `EIKONAL_ENABLE_NATIVE_OPTIMIZATIONS` | `OFF` | Add local `-march=native` with GCC or Clang. |
| `EIKONAL_ENABLE_SANITIZERS` | `OFF` | Enable AddressSanitizer and UndefinedBehaviorSanitizer. |
| `EIKONAL_ENABLE_CLANG_TIDY` | `OFF` | Run `clang-tidy` during compilation. |
| `EIKONAL_INSTALL` | top-level `ON`, subproject `OFF` | Generate install and CMake package export rules. |

`BUILD_SHARED_LIBS` is the standard CMake switch for a shared library; the default is static.
Tests, benchmarks, diagnostics and Python bindings require the complete repository;
the standalone C++ bundle contains the library, examples and user documentation.

## Examples

```bash
cmake -S . -B build -DEIKONAL_BUILD_EXAMPLES=ON
cmake --build build -j
./build/examples/eikonal_gradient_velocity_2d
./build/examples/eikonal_constant_velocity_3d
./build/examples/eikonal_multiple_sources_2d
./build/examples/eikonal_delayed_sources_2d
./build/examples/eikonal_parallel_sources_openmp  # when OpenMP is available
```

The examples calculate analytic error metrics. The 3D example uses 32,321,001 nodes and needs
several hundred MiB of memory.

## Windows source builds

The source can be included with `add_subdirectory` using either MSVC or MinGW-w64 GCC.
The `windows-msvc` and `windows-ucrt64` presets build small examples. Use the UCRT64 shell
and its MinGW CMake/Ninja for MSYS2. Actual Windows validation is pending.

## Optional Python bindings

From a complete checkout, with Python 3.10+ and a C++20 compiler:

```bash
python -m pip install ./bindings/python
```

Import `eikonal`. Inputs are CPU NumPy `float32` arrays in Fortran order with shapes
`(nz, nx)` or `(nz, ny, nx)`; index them as `[iz, ix]` or `[iz, iy, ix]`.
`solver.solve` and `solver.solve_slowness` return an array and accept optional `out=` storage.
There are no implicit array conversions. Python sources are available in the full repository;
the standalone C++ release bundle does not include them.

## Documentation

- [User guide](docs/user/README.md)
- [Numerical methods and array layout](docs/reference/README.md)
