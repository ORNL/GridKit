"""Plot a Texas7kCoupled study from its DynamicSimulation monitor CSV."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

EXAMPLE = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN = "#2769a3", "#bd5620", "#23806f"


def plot(study, monitor, case):
    with monitor.open() as stream:
        names = next(csv.reader(stream))
        data = np.loadtxt(stream, delimiter=",", ndmin=2)
    cols = dict(zip(names, data.T))
    time = cols["t"]
    solver = json.loads((EXAMPLE / study / f"{study}.solver.json").read_text())
    if not np.isclose(time[-1], solver["tmax"]) or not np.isfinite(data).all():
        raise ValueError(f"Incomplete or nonfinite {study} output")
    params = case["params"]
    flow = params["mass_flow_base"]
    mw = params["va_base"] / 1e6
    freq = params["freq_base"]
    events = [e["time"] for e in solver["events"]]
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 5.7), layout="constrained")
    ax1, ax2, ax3, ax4 = axes.flat
    if study == "BusFault":
        voltage = cols["Bus_CEDAR PARK 16 1_Vm"]
        speeds = np.array([v for k, v in cols.items() if k.endswith("_omega")]) * freq
        total = -flow * sum(v for k, v in cols.items() if k.startswith("Injection_"))
        ax1.plot(time, voltage, color=BLUE)
        ax1.set(xlim=(5.5, 7.5), title="Cedar Park bus 140241", ylabel="Voltage (p.u.)")
        ax2.fill_between(time, speeds.min(axis=0), speeds.max(axis=0), color=BLUE, alpha=0.2)
        ax2.plot(time, speeds.max(axis=0), color=BLUE, lw=1, label="Highest")
        ax2.plot(time, speeds.min(axis=0), color=GREEN, lw=1, label="Lowest")
        ax2.set(title="Synchronous machines", ylabel="Rotor frequency deviation (Hz)")
        ax2.legend()
        ax3.plot(time, total - total[0], color=ORANGE)
        ax3.set(title="All fuel-connected turbines", ylabel="Change in fuel withdrawal (kg/s)")
        pressure = cols["Junction_1_p"]
        ax4.plot(time, (pressure - pressure[0]) * params["pressure_base"] / 1000, color=GREEN)
        ax4.set(title="Gas junction 1", ylabel="Change in pressure (kPa)")
    else:
        unit = "111180_1"
        injection = next(d for d in case["devices"] if d["id"] == f"{unit}_injection")
        mpa = params["pressure_base"] / 1e6
        ax1.plot(time, cols["Junction_1_p"] * mpa, color=BLUE)
        ax1.axhline(injection["params"]["Preg"] * mpa, ls="--", color=ORANGE, label="Regulated pressure")
        ax1.set(title="Gas junction 1", ylabel="Pressure (MPa)")
        ax1.legend()
        ax2.plot(time, -cols[f"Ggov1_{unit}_ggov1_m_inj"] * flow, color=BLUE, ls="--", label="Requested")
        ax2.plot(time, -cols[f"Injection_{unit}_injection_m"] * flow, color=ORANGE, label="Delivered", alpha=0.85)
        ax2.set(title="Turbine fuel withdrawal", ylabel="Mass flow (kg/s)")
        ax2.legend()
        for name, label, color in [(f"Ggov1_{unit}_ggov1_pmech", "Shaft", BLUE),
                                   (f"Genrou_{unit}_genrou_p", "Terminal", ORANGE)]:
            power = cols[name] * mw
            ax3.plot(time, power - power[0], label=label, color=color)
        ax3.set(xlim=(0, 35), title="Generator response · first 35 s", ylabel="Change in power (MW)")
        ax3.legend()
        ax4.plot(time, cols[f"Ggov1_{unit}_ggov1_valve"], color=GREEN)
        ax4.set(title="Governor actuator", ylabel="Valve stroke (p.u.)")

    for ax in axes.flat:
        if ax.get_autoscalex_on():
            ax.set_xlim(time[0], time[-1])
        for event in events:
            ax.axvline(event, color="#777777", ls=":", lw=0.8, zorder=0)
        ax.set_xlabel("Time (s)")
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=0.2)
        ax.spines[["right", "top"]].set_visible(False)
    title = "Cedar Park bus fault" if study == "BusFault" else f"{study} at junction 1 · unit 111180-1"
    fig.suptitle(f"Texas7k  |  {title}", fontsize=14, weight="semibold")
    output = EXAMPLE / study / "figures" / "response.png"
    output.parent.mkdir(exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=("BusFault", "Withdrawal", "Replenishment"))
    parser.add_argument("monitor", type=Path)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    plot(args.study, args.monitor, json.loads(args.case.read_text()))
