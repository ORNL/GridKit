"""Plot the ACTIVSg2000 wind ramp from its validation directory."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot():
    solver = json.loads(Path("WindRamp.solver.json").read_text())
    case = json.loads(Path(solver["system_model_file"]).read_text())
    base = case["params"]["va_base"] / 1e6
    hz = case["params"]["freq_base"]
    with Path(solver["output_file"]).open() as stream:
        names = next(csv.reader(stream))
        values = np.loadtxt(stream, delimiter=",")
    data = dict(zip(names, values.T))
    t = data["t"]
    if not np.isfinite(values).all() or not np.isclose(t[-1], solver["tmax"]):
        raise ValueError("Incomplete or nonfinite simulation")

    machines = [d for d in case["devices"] if d["class"] in ("Genrou", "Gensal")]
    weights = [d["params"]["H"] * d["params"]["mva"] for d in machines]
    speed = [data[f"{d['class']}_{d['id']}_omega"] for d in machines]
    coi = hz * np.average(speed, axis=0, weights=weights)
    nadir = np.argmin(coi)
    print(f"Grid frequency nadir {hz + coi[nadir]:.7f} Hz at {t[nadir]:g} s, final {hz + coi[-1]:.7f} Hz")

    ink, grid = "#172f45", "#dae2e7"
    colors = {1050: "#2564b2", 7310: "#10796c", 7095: "#bd4b18"}
    labels = {1050: "1050  Monahans", 7310: "7310  Wharton", 7095: "7095  Wadsworth"}
    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
    fig.subplots_adjust(left=0.085, right=0.965, top=0.85, bottom=0.088, hspace=0.62)
    fig.text(0.055, 0.953, "Frequency response to falling wind speeds", color=ink, size=21, weight="bold")
    fig.text(0.055, 0.918, "ACTIVSg2000    /    Two synthetic wind histories    /    "
             "Wind speeds held constant for the final 120 s", color="#435b71", size=11)
    wind, power, freq, local = axes
    for bus, color in colors.items():
        if bus in (1050, 7310):
            wind.plot(t, data[f"Aerodynamics_{bus}_wind_aerodynamics_windspeed"],
                      color=color, lw=1.8, label=labels[bus])
            power.plot(t, base * data[f"Regcb_{bus}_wind_rotor_regcb_pbranch"], color=color, lw=1.8)
        deviation = hz * (data[f"Pmu_{bus}_pmu_freq"] - 1)
        freq.plot(t, 1e3 * deviation, color=color, lw=1.5)
        local.plot(t, 1e6 * (deviation - coi), color=color, lw=1.3, label=labels[bus])
    freq.plot(t, 1e3 * coi, color=ink, ls="--", lw=1.8, label="Grid average")
    freq.text(0.98, 0.68, f"Final frequency   {hz + coi[-1]:.6f} Hz", transform=freq.transAxes,
              color=ink, fontsize=10, ha="right")
    for ax in (wind, freq, local):
        ax.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=3,
                  fontsize=9, columnspacing=1.4, frameon=False, borderaxespad=0)
    for ax, title in zip(axes, ["Wind speed (m/s)", "Electrical output of each wind-driven group (MW)",
                                f"Frequency deviation from {hz:g} Hz (mHz)", "Local PMU minus grid average (µHz)"]):
        ax.set_title(title, loc="left", color=ink, fontsize=11, weight="bold", pad=9)
        ax.axvspan(480, t[-1], color="#f0f5fa", zorder=0)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=grid, lw=0.7)
        ax.tick_params(length=0, colors="#435b71", labelsize=9, pad=6)
        ax.set_xlim(0, t[-1])
    local.set_xticks(np.arange(0, t[-1] + 1, 60))
    local.set_xlabel("Simulation time (s)", color=ink, labelpad=8)
    fig.text(0.085, 0.019, f"Grid average uses inertia-weighted rotor speeds of all {len(machines)} "
             "synchronous machines. Shading marks the low-wind hold.", fontsize=9, color="#435b71")
    folder = Path(__file__).resolve().parent / "figures" / "WindRamp"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "ACTIVSg2000.wind.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plot()
