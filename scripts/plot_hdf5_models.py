# Plot velocity and traveltime fields from HDF5 files.

from pathlib import Path
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np


H5_PATHS = [
    Path(r"examples/Salt/output/Fresnel_slowness_result.h5"),
    Path(r"examples/Salt/output/Fresnel_velocity_result.h5"),
    Path(r"examples/Salt/output/Gaussian_slowness_result.h5"),
    Path(r"examples/Salt/output/Gaussian_velocity_result.h5"),
    Path(r"examples/Salt/output/Lomax_result.h5"),
]

# Flip velocity and traveltime data independently across all selected files.
# X flips the data horizontally and Z vertically. The coordinate axes stay fixed.
FLIP_VELOCITY_X = False
FLIP_VELOCITY_Z = False
FLIP_TRAVELTIME_X = False
FLIP_TRAVELTIME_Z = False

FIGURE_SIZE = (6, 4)
FONT_SIZE = 16
Y_INDEX = None  # Middle slice for 3D models.
ROOT = Path(__file__).resolve().parents[1]


def read_field(dataset, y, flip_x, flip_z):
    # HDF5 stores (x, z), while imshow expects (z, x).
    values = dataset[:] if y is None else dataset[:, y, :]
    if flip_x:
        values = np.flip(values, axis=0)
    if flip_z:
        values = np.flip(values, axis=1)
    return values.T


def load_model(path):
    path = ROOT / Path(path).expanduser()
    with h5py.File(path, "r") as file:
        grid = file["settings"].attrs
        label = path.name
        if "frequency" in file.attrs:
            label += f" | {file.attrs['frequency']:g} Hz"

        y = None
        ny = int(grid["ny"])
        if ny > 1:
            y = ny // 2 if Y_INDEX is None else Y_INDEX
            if not isinstance(y, (int, np.integer)) or not 0 <= y < ny:
                raise ValueError(f"Invalid slice index Y_INDEX = {y}")
            label += f"\ny = {y * grid['dy']:g} m (index {y})"

        # Grid coordinates mark pixel centers. imshow needs the outer edges.
        dx, dz = float(grid["dx"]), float(grid["dz"])
        left = float(grid.get("fx", 0)) - dx / 2
        top = float(grid.get("fz", 0)) - dz / 2
        right = left + grid["nx"] * dx
        bottom = top + grid["nz"] * dz

        return {
            "label": label,
            "extent": (left, right, bottom, top),
            "velocity": read_field(file["velocity"], y, FLIP_VELOCITY_X, FLIP_VELOCITY_Z),
            "traveltime": read_field(file["traveltime"], y, FLIP_TRAVELTIME_X, FLIP_TRAVELTIME_Z),
        }


def plot_field(models, field, title, color_label):
    fig, ax = plt.subplots(figsize=FIGURE_SIZE, dpi=300, layout="compressed")
    fig.canvas.manager.set_window_title(title)
    ax.set(xlabel="x, m", ylabel="Depth z, m")

    # Keep one color scale when switching models.
    vmin = min(np.nanmin(model[field]) for model in models)
    vmax = max(np.nanmax(model[field]) for model in models)
    first = models[0]
    image = ax.imshow(first[field], extent=first["extent"], origin="upper",
                      cmap="jet", interpolation="nearest", vmin=vmin, vmax=vmax)
    fig.colorbar(image, ax=ax, label=color_label, pad=0.03)
    heading = ax.set_title(first["label"], fontsize=FONT_SIZE)
    index = 0

    def on_key(event):
        nonlocal index
        if event.key not in ("left", "right"):
            return
        step = 1 if event.key == "right" else -1
        index = (index + step) % len(models)
        model = models[index]
        image.set_data(model[field])
        ax.set_autoscale_on(True)
        image.set_extent(model["extent"])
        heading.set_text(model["label"])
        fig.canvas.draw_idle()

    if len(models) > 1:
        fig.suptitle("Use -> and <- to switch models", fontsize=FONT_SIZE)
        fig.canvas.mpl_connect("key_press_event", on_key)
    return fig


def plot_models(paths):
    if isinstance(paths, (str, Path)):
        paths = [paths]
    models = [load_model(path) for path in paths]
    if not models:
        raise ValueError("Add files to H5_PATHS or pass file paths on the command line.")
    if len(models) > 1:
        for i, model in enumerate(models, 1):
            model["label"] = f"{i} / {len(models)}   {model['label']}"

    with plt.rc_context({"font.size": FONT_SIZE}):
        velocity = plot_field(models, "velocity", "Velocity models", "Velocity, m/s")
        traveltime = plot_field(models, "traveltime", "Traveltime fields", "Traveltime, s")
    return velocity, traveltime


if __name__ == "__main__":
    try:
        plot_models(sys.argv[1:] or H5_PATHS)
        plt.show()
    except (OSError, KeyError, ValueError) as error:
        raise SystemExit(f"Could not plot the models: {error}") from error
