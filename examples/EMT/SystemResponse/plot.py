#!/usr/bin/env python3
"""Run the EMT response examples and plot their monitor files."""

import argparse
import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

BUILD = Path(__file__).resolve().parents[3] / "build"
EXAMPLES = BUILD / "examples/EMT"
FAULT = EXAMPLES / "TransientSimulation/ThreePhaseFault"
RESPONSE = EXAMPLES / "SystemResponse"

# Solver file, voltage bus, current monitor, disturbance
CASES = {
    "ThreeBusBasic": (EXAMPLES / "Toy/ThreeBusBasic/ThreeBusBasic.solver.json", 3, "S1", "Line energization"),
    "ACTIVSg200": (FAULT / "ACTIVSg200.solver.json", 149, "fault_switch", "Three-phase fault"),
    "Hawaii": (FAULT / "Hawaii.solver.json", 1, "fault_switch", "Three-phase reactor fault"),
    "HawaiiComplete": (FAULT / "HawaiiComplete.solver.json", 1, "fault_switch", "Three-phase reactor fault"),
    "WECC240": (FAULT / "WECC240.solver.json", 4005, "fault_switch", "Three-phase reactor fault"),
    "WECC240Trip": (EXAMPLES / "TransientSimulation/GeneratorTrip/WECC240ParaEMT.solver.json",
                    1431, "palo_verde_nuclear_breaker", "Palo Verde generator trip"),
}
INK, MUTED, GRID = "#152c43", "#526779", "#dce4e9"
PHASES = ("#2465bb", "#d95227", "#00846a")


def read_monitor(path, name, bus, switch):
    with path.open() as stream:
        columns = stream.readline().strip().split(",")
    phases = [f"{key}[{i}]" for key in (f"Bus_{bus}_v", f"Switch_{switch}_i12") for i in range(1, 4)]
    speeds = [c for c in columns if c.startswith("Machine_") and c.endswith("_speed")]
    if name == "WECC240Trip":
        speeds.remove("Machine_1431_N_genrou_speed")
    channels = ["t", *phases, *(speeds or ["Pll_PLL1_omega"])]
    data = np.loadtxt(path, delimiter=",", skiprows=1, usecols=[columns.index(c) for c in channels])
    if not np.isfinite(data).all() or np.any(np.diff(data[:, 0]) < 0):
        raise ValueError(f"Invalid samples in {path}")
    return data[:, 0], data[:, 1:4] / 1000, data[:, 4:7] / 1000, data[:, 7:]


def cycle_rms(t, v, i, hz):
    """Time-weighted RMS of line voltages and phase currents over one cycle."""
    power = np.column_stack((v - np.roll(v, -1, axis=1), i)) ** 2
    reports = 20  # per cycle
    rate = reports * hz
    grid = np.arange(round(t[-1] * rate) + 1) / rate
    edge = np.column_stack([np.interp(grid, t, p) for p in power.T])
    first = np.searchsorted(t, grid[:-reports])
    last = np.searchsorted(t, grid[reports:], side="right")

    # Both samples at a switch operation belong in the window, with zero time between them.
    rms = np.empty((len(first), 6))
    for j, (lo, hi) in enumerate(zip(first, last)):
        times = np.concatenate(([grid[j]], t[lo:hi], [grid[j + reports]]))
        values = np.vstack((edge[j], power[lo:hi], edge[j + reports]))
        rms[j] = np.sqrt(hz * np.trapz(values, times, axis=0))
    vll = np.sqrt(np.mean(rms[:, :3] ** 2, axis=1))
    current = np.sqrt(np.mean(rms[:, 3:] ** 2, axis=1))
    return grid[reports:], rms, vll, current


def render(name, run, pdf):
    folder = RESPONSE / name
    solver, bus, switch, title = CASES[name]
    settings = json.loads(solver.read_text())
    case = json.loads((solver.parent / settings["system_model_file"]).read_text())
    base = next(b["params"]["base_voltage_kv"] for b in case["buses"] if b["number"] == bus)
    hz = case["params"]["freq_base"]
    events = [e["time"] for e in settings["events"]]
    settings["output_file"] = f"{name}.csv"
    if run:
        folder.mkdir(parents=True, exist_ok=True)
        settings["monitors"] = {
            "Bus": {str(bus): ["v"]},
            "Switch": {switch: ["i12"]},
        }
        if name == "ThreeBusBasic":
            settings["monitors"]["Pll"] = {"PLL1": ["omega"]}
        else:
            settings["monitors"]["Machine"] = {"*": ["speed"]}

        # Sample both WECC240 studies at 3600 Hz without changing the test inputs.
        if name in ("WECC240", "WECC240Trip"):
            settings["dt_monitor"] = 1 / 3600
        if name == "WECC240":
            settings["rel_tol"] = 1e-4

        for key in ("system_model_file", "state_file", "reference_file"):
            if key in settings:
                settings[key] = str(solver.parent / settings[key])
        solver = folder / solver.name
        solver.write_text(json.dumps(settings, indent=4) + "\n")
        subprocess.run([BUILD / "application/EMT/TransientSimulation", solver], cwd=folder, check=True)
    t, v, i, speed = read_monitor(folder / settings["output_file"], name, bus, switch)
    if t[0] != 0 or not np.isclose(t[-1], settings["tmax"]):
        raise ValueError(f"Incomplete simulation for {name}")

    ends, rms, vll, current = cycle_rms(t, v, i, hz)
    start = max(0, events[0] - 2 / hz)
    stop = min(t[-1], events[-1] + 3 / hz)
    zoom = (t >= start) & (t <= stop)
    data = np.column_stack((t[zoom], v[zoom], i[zoom]))
    np.savetxt(folder / f"{name}.waveforms.csv", data, delimiter=",", fmt="%.12g",
               comments="", header="t_s,Va_kV,Vb_kV,Vc_kV,Ia_kA,Ib_kA,Ic_kA")
    data = np.column_stack((ends, rms, vll, vll / base, current))
    np.savetxt(folder / f"{name}.rms.csv", data, delimiter=",", fmt="%.10g", comments="",
               header="t_s,Vab_kV,Vbc_kV,Vca_kV,Ia_kA,Ib_kA,Ic_kA,VLL_kV,VLL_pu,I_kA")

    fig, axes = plt.subplots(3, 2, figsize=(13, 9), gridspec_kw={"width_ratios": [1.4, 1]})
    fig.subplots_adjust(left=.071, right=.978, top=.834, bottom=.077, wspace=.18, hspace=.55)
    fig.text(.071, .942, name, size=22, weight="bold", color=INK)
    fig.text(.071, .901, f"{title}    /    Bus {bus}    /    {base:g} kV    /    {hz:g} Hz", size=12, color=MUTED)
    commands = ["Open"] if len(events) == 1 else ["Close", "Open"]
    timing = "     ".join(f"{s} command   {e * 1000:g} ms" for s, e in zip(commands, events))
    fig.text(.978, .945, timing, ha="right", size=11, color=INK, weight="bold")
    fig.text(.978, .902, f"Current through {switch}", ha="right", size=11, color=MUTED)

    window = (ends >= start) & (ends <= stop)
    for j, (signals, values) in enumerate(((v, vll), (i, current))):
        left, right = axes[j]
        for k, color in enumerate(PHASES):
            left.plot(1000 * t[zoom], signals[zoom, k], lw=1.15, color=color, label="ABC"[k])
        right.plot(1000 * ends[window], values[window], color=PHASES[j], lw=1.9)
        for axis in (left, right):
            axis.set_xlim(1000 * start, 1000 * stop)
            for event in events:
                axis.axvline(1000 * event, color=MUTED, lw=1, ls="--", zorder=1)
            if j:
                axis.set_xlabel("Time (ms)")
            else:
                axis.tick_params(labelbottom=False)
        left.set_title(("Phase voltage (kV)", "Switch current (kA)")[j])
        right.set_title(("Line-to-line RMS voltage (kV)", "RMS current (kA)")[j])
    axes[0, 0].legend(loc="lower right", bbox_to_anchor=(1, 1.01), ncol=3,
                      borderaxespad=0, columnspacing=1.3, handlelength=1.5)
    left, right = axes[2]
    left.set_title("Line-to-line RMS voltage (p.u.)")
    left.plot(ends, vll / base, lw=1.6, color=PHASES[0])
    if name == "ThreeBusBasic":
        right.set_title("PLL frequency estimate (Hz)")
        right.plot(t, speed[:, 0] / (2 * np.pi), color=PHASES[2], lw=1.3)
    else:
        right.set_title(f"Rotor speed (p.u.)    /    {speed.shape[1]} machines")
        right.fill_between(t, speed.min(axis=1), speed.max(axis=1), color="#b3dfd6", label="Range")
        right.plot(t, speed.mean(axis=1), color="#007566", lw=1.4, label="Mean")
        right.legend(loc="lower left" if name == "WECC240Trip" else "upper right", ncol=2, fontsize=8)
    for axis in axes[2]:
        axis.set_xlim(0, t[-1])
        axis.set_xlabel("Time (s)")
        for event in events:
            axis.axvline(event, color=MUTED, lw=.9, ls="--", zorder=1)
    for axis in axes.flat:
        axis.grid(axis="y", color=GRID, lw=.75)
        axis.set_axisbelow(True)
        axis.margins(x=0)
        axis.ticklabel_format(useOffset=False)
    figures = folder / "figures"
    figures.mkdir(exist_ok=True)
    fig.savefig(figures / f"{name}.png", dpi=155)
    pdf.savefig(fig)
    plt.close(fig)
    before = np.searchsorted(ends, events[0], side="right") - 1
    print(f"{name:16} {vll[before]:9.3f} {vll.min():9.3f} {vll.max():9.3f} {vll[-1]:9.3f} {current.max():9.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="simulate before plotting")
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 10, "axes.titlelocation": "left", "axes.titlepad": 10,
                         "axes.titleweight": "bold", "axes.titlesize": 12, "axes.titlecolor": INK,
                         "axes.labelcolor": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": GRID, "xtick.color": MUTED, "ytick.color": MUTED,
                         "legend.frameon": False, "pdf.fonttype": 42})
    print("Case               Pre kV    Min kV    Max kV  Final kV   Peak kA")
    RESPONSE.mkdir(parents=True, exist_ok=True)
    with PdfPages(RESPONSE / "SystemResponse.pdf") as pdf:
        for name in CASES:
            render(name, args.run, pdf)
