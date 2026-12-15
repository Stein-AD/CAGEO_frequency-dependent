# Plotting HDF5 data

The uv project covers only the `scripts` directory. You need Python 3.11 or
later and uv. Run all commands from the repository root.

Install the dependencies listed in `scripts/uv.lock` into `scripts/.venv`.

```powershell
uv sync --project scripts --locked
```

After running the Salt example, use this command to view the velocity model
smoothed with the Gaussian filter.

```powershell
uv run --project scripts --locked scripts/plot_hdf5_models.py examples/Salt/output/Gaussian_velocity_result.h5
```

To view several files, separate their paths with spaces. The script resolves
relative paths from the repository root. If you omit the arguments, it uses
the `H5_PATHS` list.

If you installed uv with pip and the `uv` command is unavailable, use `python -m uv` instead.
