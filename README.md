# Frequency-dependent smoothing

The program reads an INI configuration file and writes a separate HDF5 file
for each enabled smoothing method. Each file contains the smoothed velocity
model, the corresponding traveltimes, and the run settings.

See the `[INPUT]` section of [the Salt example](examples/Salt/FDS.ini).
The attributes of the `/settings` group use the same names as the INI keys.
Boolean values are stored as `0` or `1`.

## Numerical precision

The project's C++ code uses 32-bit `float` values for all floating-point
operations, including intermediate calculations and summation. The HDF5
datasets `/velocity` and `/traveltime` use `float32`.

## Building for Windows x64

The `build_tools` directory includes CMake 4.4.0 and MinGW-w64 (GCC 16.2.0,
POSIX, SEH, UCRT, rev1) with GNU Make 4.4.1 and OpenMP. You can build the
project without installing tools or changing the system `PATH`. From the
repository root, run the command for your preferred build configuration.

```powershell
.\build_tools\build.bat release
.\build_tools\build.bat debug
```

By default, `build.bat` builds the Release configuration. Build output goes
to `build/release` or `build/debug`. To run the program on another computer,
copy the executable and the five DLLs from the same directory. If you move
the source tree, leave the `build` directory behind and rebuild the project
in the new location.

The build uses `external_libs/HDF5_Highfive` and `external_libs/eikonal-solvers-1.1.0`.

## Running Lomax, Gaussian, and Fresnel smoothing

Run the following command from the repository root.

```powershell
.\build\release\frequency_dependent_smoothing.exe examples/Salt/FDS.ini
```

The only required argument is the path to the configuration file. Use an
absolute path or a path relative to the current working directory. Enclose
paths that contain spaces in quotes.

The program creates an `output` directory next to the configuration file
and writes one file per enabled method.

| Output file | Smoothing method |
| --- | --- |
| `Lomax_result.h5` | Lomax |
| `Gaussian_velocity_result.h5` | Gaussian smoothing of velocity |
| `Gaussian_slowness_result.h5` | Gaussian smoothing of slowness |
| `Fresnel_velocity_result.h5` | Fresnel smoothing of velocity |
| `Fresnel_slowness_result.h5` | Fresnel smoothing of slowness |

The filenames are fixed. Before rerunning the program, move or delete the previous
results. The program checks all selected filenames before starting the
calculation and stops if any output file already exists. If a method fails,
the program removes that method's incomplete file.

## Viewing the results

Run these commands from the repository root to view the Salt results.

```powershell
python -m pip install numpy h5py matplotlib
python scripts/plot_hdf5_models.py
```

By default, the script reads all `*_result.h5` files in `examples/Salt/output`.
To select other files, pass their paths on the command line or edit `H5_PATHS`
in the script. Relative paths start at the repository root.

Velocity and traveltime appear in separate windows. Press ← or → in either
window to switch files. Each window keeps the same color scale across files.
Depth increases downward. Adjust `FIGURE_SIZE` and `FONT_SIZE` in the script
to change the initial window size and fixed font size.

- `FLIP_VELOCITY_X` and `FLIP_VELOCITY_Z` flip only the velocity models.
- `FLIP_TRAVELTIME_X` and `FLIP_TRAVELTIME_Z` flip only the traveltime fields.

X flips the data horizontally and Z flips it vertically. The coordinates
stay fixed. All flips are off by default and apply to every file in the list
when enabled. For 3D models, the script displays an x–z slice through the
middle of the y-axis. Set `Y_INDEX` to select a different slice.

### Configuration

The parser handles whitespace, a UTF-8 byte order mark (BOM), and comments
starting with `;` or `#`. Valid Boolean values are `true`, `false`, `1`, and `0`.
Section names and keys are case-sensitive. The parser reports an error for
unknown or duplicate keys, invalid values, or missing required parameters.

You must specify the grid dimensions, grid spacings, source coordinates,
frequency (`freq`), and velocity model file (`velFile`). The `Settings`
structure defines the defaults for all other parameters.

Use the following independent flags in `[INPUT]` to select any combination
of methods.

```ini
smooth_Lomax=true
smooth_Gaussian_velocity=true
smooth_Gaussian_slowness=true
smooth_Fresnel_velocity=true
smooth_Fresnel_slowness=true
```

The program runs the enabled methods once each in the order shown. Each
method starts from the original model in `velFile` and saves its result
in a separate HDF5 file. All methods use the same positive frequency `freq`
in hertz. For example, `freq=10.0` sets the frequency to 10 Hz.

All five flags are optional and default to `false`. They replace the
obsolete `smooth` and `SmoothMethod` keys, which you should remove from
older configurations. Each enabled method must support the specified grid
dimensions. The program checks that method-specific parameters are positive
only when the corresponding method is enabled.

### Lomax smoothing

Setting `smooth_Lomax=true` calls `lomax::smooth_along_wavefront_2d`.
The implementation in `src/smoothing/Lomax_smoothing` is a port of
`IterativeSmoothing_(Gauss,Lomax)_new/Lomax_smoothing_2d.cpp`, including
the Lomax window and bilinear interpolation.

Lomax smoothing operates in the 2D x–z plane (`ny=1`, `y=0`). The grid
origin is (`fx`, `fz`), and the source (`x`, `z`) must lie within the grid.
At the boundaries, the method computes derivatives using the available
grid nodes. It leaves the velocity at the source node unchanged.

The program resolves `velFile` relative to the directory containing the
configuration file. Absolute paths are also valid. As in the original
implementation, the 2D input is a binary array of `nx * nz` values of type
`float32`, indexed by `iz + nz * ix`. All velocities must be finite and
positive.

A second-order eikonal solver computes traveltimes and wavefront normals.
The method then smooths the model along the tangent to the wavefront.

### Fresnel smoothing

Both `smooth_Fresnel_velocity` and `smooth_Fresnel_slowness` use a window
oriented by the wavefront normals derived from traveltimes in the original
model. Both require a 2D grid (`ny=1`) and a positive `Kr`.

First, an isotropic Gaussian filter smooths the coefficient field `alpha_raw`
in two one-dimensional passes, first along z and then along x. The minimum
velocity in the original model determines the filter width. The cutoff radii
match those of the Fresnel window. The following formulas give the width
and radius in grid samples along each axis.

```text
alpha_raw = (2*freq/v)^2
sigma_axis = min(v)/(sqrt(8)*freq*spacing_axis)
radius_axis = floor(max(v)/(2*freq*spacing_axis)) + 1
alpha = GaussianFilter(alpha_raw)
```

Both stages extend the model beyond the grid by repeating the nearest edge
values. The standalone Gaussian smoothing settings (`sigma_x/y/z`,
`gaussian_match_fresnel_width`, and `gaussian_replicate_edges`) have no
effect on the calculation of `alpha`.

Only the second stage uses the normals and `Kr`. It smooths the original
model once with weights `exp(-alpha*(p_tangent^2 + Kr*p_normal^2))`.
Each weight uses the coefficient at the window center and the normal at
the neighboring node. Both variants use the same weights.

```text
Fresnel_velocity: v_out = sum(w*v)/sum(w)
Fresnel_slowness: v_out = sum(w)/sum(w/v)
```

### Gaussian smoothing

Use `smooth_Gaussian_velocity` or `smooth_Gaussian_slowness` to select the
quantity to smooth. Both variants use a separable Gaussian filter with
one-dimensional convolutions along each axis and reflection at the
boundaries by default.

When `gaussian_match_fresnel_width=false`, the filter uses the standard
deviations from the configuration file. When `gaussian_match_fresnel_width=true`,
it derives the standard deviations and radii from the base Fresnel window.
This mode requires a 2D grid (`ny=1`).

```text
v_ref = max(v_original)
sigma_axis = v_ref/(sqrt(8)*freq*spacing_axis)
radius_axis = floor(v_ref/(2*freq*spacing_axis)) + 1
```

The Gaussian filter uses a single kernel throughout the model, so both
formulas use the maximum velocity in the original model. The parameter
`Kr` affects only the oriented Fresnel window.

When matching the Fresnel width, the filter ignores the configured standard
deviations. Neither the grid size nor the usual four-sigma cutoff limits the
radius. Gaussian smoothing requires no preliminary smoothing of the model
or calculation of traveltimes and normals in the original model. The program
computes the final traveltimes from the smoothed velocity.

In this mode, the HDF5 root attributes include `gaussian_window_mode=fresnel_width`
and the actual values of `sigma_x/y/z` and `radius_x/y/z`. The `/settings`
group stores the input configuration.

The earlier example guide, `examples/Gauss_check/README.md`, is absent from
this checkout.

The Gaussian implementation in `src/smoothing/Gaussian_smoothing` includes
`gaussian_smoothing_3d.cpp/.hpp` and uses OpenMP to parallelize the
separable convolutions. It supports both 2D (`ny=1`) and 3D grids.
The following example shows the settings in `[INPUT]`.

```ini
smooth_Lomax=false
smooth_Gaussian_velocity=true
smooth_Gaussian_slowness=false
smooth_Fresnel_velocity=false
smooth_Fresnel_slowness=false
sigma_x=1.0
sigma_y=1.0
sigma_z=1.0
```

The standard deviations `sigma_x`, `sigma_y`, and `sigma_z` are measured
in grid samples. Each must be finite and positive and defaults to `1.0`.
The physical width along each axis is `sigma_axis * spacing_axis`.

With `gaussian_match_fresnel_width=false`, the standard deviations are
independent of frequency. The filter truncates the kernel at four standard
deviations and caps the radius at `(axis_size - 1) / 2`. It skips axes
with only one grid node.

Set `gaussian_replicate_edges=true` to repeat the nearest edge value outside
the grid. The default (`false`) reflects the data at the boundaries.
This option applies to both velocity and slowness smoothing in 2D and 3D
with fixed standard deviations, and in 2D with `gaussian_match_fresnel_width=true`.
It leaves the standard deviations and radii unchanged. The program stores
the value in the `gaussian_replicate_edges` attribute of `/settings`.

For 3D models, the input `float32` array uses the index
`iz + nz * (iy + ny * ix)`. The y-axis starts at 0, and the source must
lie within the grid.

`Gaussian_slowness` averages `1/v` and converts the result back to velocity
using `v_out = 1/GaussianFilter(1/v)`. It applies a single separable filter
in all supported modes, including fixed standard deviations in 2D and 3D
and a frequency-dependent window matched to the Fresnel width in 2D.

## Traveltimes and HDF5 output

The input file and the HDF5 dataset `/velocity` always contain velocities
in m/s. The program computes traveltimes from the velocity it saves.
For Gaussian and Fresnel smoothing, the root attribute `smoothing_quantity`
indicates whether the method averaged `velocity` or `slowness`.

All methods use `eikonal::DirtyNastyFmm` with the `finite_difference_second_order`
scheme from `external_libs/eikonal-solvers-1.1.0`. The program reads the
original model once. If Lomax or Fresnel smoothing is enabled, it computes
the original traveltimes and normals once and shares them across those
methods. Each method computes traveltimes for its own smoothed model.
The reported `elapsed` time for each method excludes this shared preparation.

Each output file contains three top-level entries.

| HDF5 path | Contents |
| --- | --- |
| `/settings` | Run parameters stored as group attributes |
| `/velocity` | Smoothed velocity model |
| `/traveltime` | Traveltimes in the smoothed model |

The program writes the arrays directly to `/velocity` and `/traveltime`.
Their shape is `(nx, nz)` when `ny=1` and `(nx, ny, nz)` for 3D Gaussian
smoothing. The root attributes `method` and `frequency` identify the method
and frequency. The attributes `eikonal_solver` and `eikonal_scheme` identify
the solver and its numerical scheme. The `/settings` group also stores the
frequency as `freq`.

If all five flags are disabled, the program creates no output files.
