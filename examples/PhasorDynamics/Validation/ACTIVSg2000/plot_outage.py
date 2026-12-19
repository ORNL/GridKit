"""Plot the ACTIVSg2000 generator outage from its validation directory."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def response():
    solver = json.loads(Path("GeneratorOutage.solver.json").read_text())
    case = json.loads(Path(solver["system_model_file"]).read_text())
    devices = {d["id"]: d for d in case["devices"]}
    event, = solver["events"]
    branch = devices[event["device"]]
    island = branch["ports"]["bus1"]
    base = case["params"]["va_base"] / 1e6
    hz = case["params"]["freq_base"]

    with Path(solver["output_file"]).open() as stream:
        names = next(csv.reader(stream))
        values = np.loadtxt(stream, delimiter=",")
    data = dict(zip(names, values.T))
    t = data["t"]
    if not np.isfinite(values).all() or not np.isclose(t[-1], solver["tmax"]):
        raise ValueError("Incomplete or nonfinite simulation")

    machines = [d for d in devices.values() if d["class"] in ("Genrou", "Gensal")]
    connected = [d for d in machines if d["ports"]["bus"] != island]
    unit, = [d for d in machines if d["ports"]["bus"] == island]
    weights = [d["params"]["H"] * d["params"]["mva"] for d in connected]
    speed = [data[f"{d['class']}_{d['id']}_omega"] for d in connected]
    coi = hz * (1 + np.average(speed, axis=0, weights=weights))
    output = base * data[f"{unit['class']}_{unit['id']}_p"]
    flow = base * data[f"Branch_{branch['id']}_p2"]
    current = data[f"Branch_{branch['id']}_im2"]
    after = t > event["time"] + 0.5 * solver["dt_monitor"]
    if flow[0] <= 0 or np.any(current[after] != 0) or np.max(np.abs(output[after])) > 0.01:
        raise ValueError("The generator did not disconnect")

    buses = {b["number"]: b["name"] for b in case["buses"]}
    pmu = {d["ports"]["bus"]: hz * data[f"Pmu_{d['id']}_freq"]
           for d in devices.values() if d["class"] == "Pmu"}
    voltage = {bus: data[f"Bus_{buses[bus]}_Vm"] for bus in pmu}
    wind = base * sum(v for k, v in data.items() if k.endswith("_pbranch"))
    command = base * sum(v for k, v in data.items() if k.endswith("_pext"))
    nadir = np.argmin(coi)
    print(f"Generation {output[0]:.2f} MW, grid delivery {flow[0]:.2f} MW")
    print(f"Grid frequency nadir {coi[nadir]:.5f} Hz at {t[nadir]:.2f} s, final {coi[-1]:.5f} Hz")
    return t, event["time"], coi, flow, pmu, voltage, wind, command


def plot():
    t, trip, coi, flow, pmu, voltage, wind, command = response()
    ink, grid = "#172f45", "#dae2e7"
    colors = {7095: "#bd4b18", 7310: "#10796c", 1050: "#2564b2"}
    labels = {7095: "7095  Wadsworth", 7310: "7310  Wharton", 1050: "1050  Monahans"}
    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True,
                             gridspec_kw={"height_ratios": [1.45, 1, 1, 0.72]})
    fig.subplots_adjust(left=0.085, right=0.965, top=0.848, bottom=0.09, hspace=0.58)
    fig.text(0.055, 0.953, "Generator outage at Wadsworth", color=ink, size=22, weight="bold")
    fig.text(0.055, 0.919, f"ACTIVSg2000    /    Transformer 7099–7095 opens at {trip:g} s    /    "
             f"{flow[0]:,.1f} MW lost at the grid connection", color="#435b71", size=11)
    freq, volts, plants, line = axes
    for bus, color in colors.items():
        freq.plot(t, pmu[bus], color=color, lw=1.35, label=labels[bus])
        volts.plot(t, voltage[bus], color=color, lw=1.5)
    freq.plot(t, coi, color=ink, lw=2, ls="--", label="Grid average")
    i = np.argmin(coi)
    freq.scatter(t[i], coi[i], s=22, color=ink, zorder=4)
    freq.annotate(f"Grid minimum   {coi[i]:.3f} Hz at {t[i]:.2f} s",
                  (t[i], coi[i]), xytext=(52, -44), textcoords="offset points",
                  color=ink, fontsize=9, arrowprops={"arrowstyle": "-", "color": ink})
    local = pmu[7095].min()
    freq.annotate(f"Switching transient   {local:.3f} Hz at bus 7095",
                  (trip, local), xytext=(10, 4), textcoords="offset points",
                  color=colors[7095], fontsize=9)
    freq.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=4,
                fontsize=9, columnspacing=1.4, frameon=False, borderaxespad=0)
    plants.plot(t, command - command[0], color=ink, lw=1.8, ls="--", label="REPCE command")
    plants.plot(t, wind - wind[0], color="#10796c", lw=1.8, label="Electrical output")
    plants.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=2,
                  frameon=False, fontsize=9, borderaxespad=0)
    line.step(t, flow, where="post", color=ink, lw=2)
    line.fill_between(t, flow, step="post", color="#dde9f4")
    line.text(0.985, 0.4, "Transformer open    /    0 MW", ha="right",
              color=ink, fontsize=10, transform=line.transAxes)
    line.set_ylim(-0.08 * flow[0], 1.12 * flow[0])
    for ax, title in zip(axes, ["Frequency (Hz)", "Voltage magnitude (p.u.)",
                                "Wind plant change (MW)", "Transformer delivery to bus 7095 (MW)"]):
        ax.set_title(title, loc="left", color=ink, fontsize=11, weight="bold", pad=9)
        ax.axvline(trip, color="#8b98a4", lw=1, ls=":")
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=grid, lw=0.7)
        ax.tick_params(length=0, colors="#435b71", labelsize=9, pad=6)
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.set_xlim(0, t[-1])
    line.set_xlabel("Simulation time (s)", color=ink, labelpad=8)
    fig.text(0.085, 0.019, "Grid average uses inertia-weighted rotor speeds of 333 connected machines. "
             "Wind speeds stay at 10.0 and 10.5 m/s.", fontsize=9, color="#435b71")
    folder = Path(__file__).resolve().parent / "figures" / "GeneratorOutage"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "ACTIVSg2000.outage.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plot()
