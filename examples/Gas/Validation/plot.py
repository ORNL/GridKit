#!/usr/bin/env python3
"""Plot GridKit results alongside GasTranSim reference data."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e3e2df"
COLORS = ("#2a78d6", "#eb6834", "#1baf7a")
# Unit and the case parameter that scales the per-unit monitor to SI
UNITS = {
    "p": ("MPa", 1e-6, "pressure_base"),
    "mout1": ("kg/s", 1.0, "mass_flow_base"),
    "mout2": ("kg/s", 1.0, "mass_flow_base"),
}


def load(path):
    """Read column names, times, and values from a CSV."""
    with path.open() as stream:
        columns = stream.readline().strip().split(",")[1:]
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    return columns, data[:, 0], data[:, 1:]


def label(column, params):
    """Get the monitor name, unit, and scale of a monitor column."""
    model, rest = column.split("_", 1)
    component, monitor = rest.rsplit("_", 1)
    unit, scale, base = UNITS[monitor]
    return f"{model} {component} {monitor}", unit, scale * params[base]


def style(axis, title, ylabel):
    axis.set_facecolor(SURFACE)
    axis.set_title(title, loc="left", color=INK, fontsize=11, fontweight="semibold", pad=6)
    axis.grid(True, color=GRID, lw=0.6)
    axis.set_axisbelow(True)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_color(GRID)
    axis.spines["bottom"].set_color(GRID)
    axis.tick_params(colors=MUTED, labelsize=9)
    axis.set_ylabel(ylabel, color=MUTED, fontsize=9)


def plot(output, reference, png, title, params):
    """Save each monitored variable over its difference, one column per variable."""
    columns, time, values = load(output)
    reference_columns, reference_time, reference_values = load(reference)
    if columns != reference_columns:
        raise ValueError("Output and reference CSV columns differ")
    if len(time) != len(reference_time) or not np.allclose(time, reference_time, rtol=0.0, atol=1e-6):
        raise ValueError("Output and reference time grids differ")

    error = values - reference_values
    series = len(columns)
    figure, axes = plt.subplots(2, series, figsize=(5.5 * series, 6), sharex=True, squeeze=False, dpi=150)
    figure.patch.set_facecolor(SURFACE)
    for index, column in enumerate(columns):
        name, unit, scale = label(column, params)
        value_axis, error_axis = axes[0, index], axes[1, index]
        value_axis.plot(reference_time, scale * reference_values[:, index], color=COLORS[1], lw=1.6, label="GasTranSim")
        value_axis.plot(time, scale * values[:, index], color=COLORS[0], lw=1.0, ls="--", label="GridKit")
        style(value_axis, name, unit)

        relative = np.abs(error[:, index]).max() / np.abs(reference_values[:, index]).max()
        error_axis.plot(time, scale * error[:, index], color=COLORS[2], lw=0.8)
        style(error_axis, f"Difference · max {100 * relative:.2f} %", unit)
        error_axis.set_xlabel("time (s)", color=MUTED, fontsize=9)

        lower, upper = value_axis.get_ylim()
        error_axis.set_ylim((lower, upper) if lower < 0 < upper else (-0.5 * (upper - lower), 0.5 * (upper - lower)))

    axes[0, 0].legend(frameon=False, fontsize=9, labelcolor=MUTED)
    axes[0, 0].set_xlim(time[0], time[-1])
    figure.suptitle(title, x=0.02, ha="left", color=INK, fontsize=14, fontweight="semibold")
    figure.tight_layout()
    figure.savefig(png, facecolor=SURFACE)
    plt.close(figure)


def main():
    """Plot the CSV files listed in a solver JSON.

    After running the simulation:

        python plot.py path/to/OnePipeFast.solver.json --dir figures

    Leave out --dir to save the plot beside the output CSV.
    """
    parser = argparse.ArgumentParser(description="Plot a validation simulation.")
    parser.add_argument("solver", type=Path, help="*.solver.json from the completed simulation's build directory")
    parser.add_argument("--dir", type=Path, help="PNG folder (default: beside the output CSV)")
    args = parser.parse_args()
    solver_path = args.solver.resolve()
    solver_dir = solver_path.parent
    try:
        solver = json.loads(solver_path.read_text())
        case = json.loads((solver_dir / solver["system_model_file"]).read_text())
        case_name = case.get("header", {}).get("case_name", solver_path.stem)
        output = solver_dir / solver["output_file"]
        reference = solver_dir / solver["reference_file"]
        png = (args.dir or output.parent).resolve() / f"{output.stem}.png"
        png.parent.mkdir(parents=True, exist_ok=True)
        plot(output, reference, png, case_name, case["params"])
        print(f"Saved {png}")
    except KeyError as error:
        parser.error(f"Missing JSON field: {error}")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
