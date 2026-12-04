"""Plot the Texas7k electrical and gas responses over the study interval."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
from matplotlib.ticker import FuncFormatter

COLORS = LinearSegmentedColormap.from_list("response", ["#a7c5cb", "#347f91", "#214f77", "#84314e"])


def traces(axis, time, values, colors):
    points = np.empty((len(values), len(time), 2))
    points[:, :, 0] = time
    points[:, :, 1] = values
    axis.add_collection(LineCollection(points, colors=colors, linewidths=.65), autolim=False)


def plot(study_path, destination):
    study = json.loads(study_path.read_bytes())
    case = json.loads((study_path.parent / study["system_model_file"]).read_bytes())
    with (study_path.parent / study["output_file"]).open() as stream:
        header = stream.readline().strip().split(",")
        columns = {name: i for i, name in enumerate(header)}
        if header[0] != "t" or len(columns) != len(header):
            raise ValueError("Expected unique wide-format monitor columns")
        data = np.loadtxt(stream, delimiter=",")
    time = data[:, 0]
    if time[0] != 0 or time[-1] != study["tmax"] or not np.isfinite(data).all():
        raise ValueError("Incomplete simulation output")

    buses, devices = case["buses"], case["devices"]
    voltage = data[:, [columns[f"Bus_{b['name']}_Vm"] for b in buses if b["class"] == "Bus"]].T
    gas_buses = [b for b in buses if b["class"] in ("GasBus", "GasBusInfinite")]
    pressure = data[:, [columns[f"GasBus_{b['name']}_p"] for b in gas_buses]].T
    governors = [d for d in devices if d["class"] in ("Ggov1", "Hygov", "Tgov1")]
    power = data[:, [columns[f"{d['class']}_{d['id']}_pmech"] for d in governors]].T
    power = (power - power[:, :1]) * (case["params"]["va_base"] / 1e6)
    pressure = (pressure - pressure[:, :1]) / 1000

    pipes = [d for d in devices if d["class"] == "GasBranch"]
    linepack = data[:, [columns[f"GasBranch_{d['id']}_linepack"] for d in pipes]].T
    linepack -= linepack[:, :1]

    panels = [
        ("Bus voltage magnitude", r"$|V|$ (p.u.)", voltage, 0),
        ("Generator mechanical power", r"$\Delta P_{\mathrm{m}}$ (MW)", power, .05),
        ("Pipeline linepack", r"$\Delta$ linepack (kg)", linepack, .1),
        ("Gas pressure", r"$\Delta p$ (kPa)", pressure, .01),
    ]
    destination.mkdir(parents=True, exist_ok=True)
    stem = study_path.name.removesuffix(".solver.json").removesuffix(f".{time[-1]:g}s")
    events = study["events"]
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 6.8), sharex=True, layout="constrained")
    for axis, (title, unit, values, floor) in zip(axes.flat, panels):
        peak = np.max(np.abs(values - values[:, :1]), axis=1)
        order = np.argsort(peak, kind="stable")
        threshold = max(floor, .002)
        norm = SymLogNorm(linthresh=threshold, vmin=0, vmax=max(peak.max(), threshold))
        colors = COLORS(norm(peak[order]))
        if values is pressure and events[0]["type"] == "gas_injection":
            traces(axis, time, values[order[:-2]], colors[:-2])
            for i, color in zip(order[-2:][::-1], ("#84314e", "#214f77")):
                axis.plot(time, values[i], color=color, lw=1.1, label=gas_buses[i]["name"])
            axis.legend(loc="lower right", frameon=False)
        else:
            traces(axis, time, values[order], colors)
        lower, upper = values.min(), values.max()
        show_small_changes = values is linepack or (values is pressure and events[0]["type"] == "fault_on")
        if show_small_changes and peak.max() > 80 * floor:
            axis.set_yscale("symlog", linthresh=floor)
            axis.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
            unit += " · symlog"
        if floor:
            lower, upper = min(lower, -floor), max(upper, floor)
        margin = (upper - lower) * .05
        axis.set(xlim=(0, time[-1]), ylim=(lower - margin, upper + margin), ylabel=unit)
        axis.set_title(title, loc="left", fontsize=13, weight="semibold")
        axis.grid(axis="y", linewidth=.55, color="#dfe6e8")
        axis.set_axisbelow(True)
        axis.axvline(events[0]["time"], color="#846547", lw=.85, ls="--", zorder=3)
        if events[0]["type"] == "fault_on":
            axis.axvspan(events[0]["time"], events[1]["time"], color="#d6a873", alpha=.2, lw=0)
    for axis in axes[1]:
        axis.set_xlabel("Time (s)")
    fig.savefig(destination / f"{stem}.{time[-1]:g}s.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("figures", type=Path)
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#b8c4c8", "text.color": "#203542", "axes.labelcolor": "#314a58",
                         "xtick.color": "#50636b", "ytick.color": "#50636b"})
    plot(args.solver, args.figures)
