#!/usr/bin/env python3
"""Simulate the WECC240 relay scenarios and plot the measured responses."""

import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
CASE = ROOT / "cases/PhasorDynamics/WECC240/WECC240.case.json"
APP = ROOT / "build/application/PhasorDynamics/DynamicSimulation"
FEEDS = ("4104_5004_1", "5003_5004_1")
LABELS = ("BELL  4104", "CA230TO  5003")
BLUE, ORANGE, GREEN = "#1464a5", "#c4491b", "#087c66"
INK, GRAY, GRID = "#152a40", "#485e70", "#dae3e9"
COLORS = (BLUE, ORANGE)
STYLES = ("-", (0, (4, 2)))
FAULT = "#fff2d5"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": GRAY, "ytick.color": GRAY, "lines.linewidth": 2.2})


def monitored_case():
    """Select the study channels without changing the validation case's output layout."""
    case = json.loads(CASE.read_text())
    for bus in case["buses"]:
        if bus["number"] in (4104, 5003, 5004):
            bus["mon"] = ["Vm"]
    for device in case["devices"]:
        if device["class"] == "Genrou":
            device.pop("mon", None)
        elif device["class"] == "InverseTimeRelay":
            device["mon"] = ["input_mag", "x", "trip"]
        elif device["id"] in ("branch_" + key for key in FEEDS):
            device["mon"] = ["im1", "im2"]
    return case


def simulate(name, case):
    solver = HERE / f"WECC240.{name}.solver.json"
    config = json.loads(solver.read_text())
    subprocess.run([APP, solver], cwd=HERE, input=json.dumps(case), text=True, check=True)
    data = np.genfromtxt(HERE / config["output_file"], names=True, delimiter=",")
    t = data["t"]
    assert np.isclose(t[-1], config["tmax"]) and np.all(np.diff(t) >= 0)
    assert all(np.isfinite(data[k]).all() for k in data.dtype.names)
    for key in FEEDS:
        np.testing.assert_allclose(data[f"Branch_branch_{key}_im2"],
                                   data[f"InverseTimeRelay_{key}_input_mag"], atol=1e-10)
    check(data, config["events"][-1])
    return data


def time_ms(data):
    return (data["t"] - 1.0) * 1000


def signal(data, feed, var):
    return data[f"InverseTimeRelay_{FEEDS[feed]}_{var}"]


def trip_time(data, feed):
    """Interpolate the first crossing of the breaker's half-open threshold."""
    trip = signal(data, feed, "trip")
    j = np.flatnonzero(trip >= 0.5)[0]
    return np.interp(0.5, trip[j-1:j+1], time_ms(data)[j-1:j+1])


def check(data, event):
    voltage = data["Bus_CA230_Vm"]
    for bus in ("BELL", "CA230TO"):
        assert data[f"Bus_{bus}_Vm"][-1] > 1
    if event["type"] == "fault_off":
        for i in range(2):
            assert np.max(signal(data, i, "trip")) < 0.01
            assert signal(data, i, "x")[-1] < 0.01
        assert np.min(voltage[-100:]) > 1
        print("Neither relay tripped.")
        return

    # Check the shunt current and both fault-side terminals through the end of the run.
    current = voltage / np.hypot(event["R"], event["X"])
    delay = (data["t"] - event["time"]) * 1000
    for i in range(2):
        s = signal(data, i, "trip")
        when = trip_time(data, i) - (event["time"] - 1.0) * 1000
        assert when > 0 and np.min(s[delay > when + 60]) > 0.99
        current = np.maximum(current, signal(data, i, "input_mag"))
        print(f"{LABELS[i]} trip at {when:.1f} ms")
    assert np.max(current[delay > 400]) < 1e-6
    isolated = np.flatnonzero(current >= 1e-6)[-1] + 1
    print(f"All three currents below 1e-6 p.u. from {delay[isolated]:.0f} ms")


def panel(ax, label, limits, end):
    ax.set_xlim(-30, end)
    ax.set_ylim(*limits)
    ax.set_ylabel(label, labelpad=10, weight="medium")
    ax.yaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)
    for side in ("left", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)


def title(fig, heading, subtitle):
    fig.text(0.09, 0.955, "WECC240     /     CA230    ·    BUS 5004    ·    230 kV",
             color=GREEN, fontsize=10, weight="bold")
    fig.text(0.09, 0.899, heading, fontsize=20, weight="bold")
    fig.text(0.09, 0.856, subtitle, color=GRAY, fontsize=11)


def legend(fig, labels, colors, styles=("-", "-"), fault=False):
    handles = [Line2D([], [], color=c, lw=2.5, ls=s) for c, s in zip(colors, styles)]
    if fault:
        handles.append(Patch(facecolor=FAULT, edgecolor="#daa343"))
        labels = (*labels, "Fault applied")
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.085, 0.836),
               ncol=len(labels), frameon=False, borderaxespad=0, columnspacing=2.3)


def mark(ax, x, label, y=1.04, color=GRAY, align="center"):
    ax.axvline(x, color=color, ls=(0, (3, 3)), lw=1, alpha=0.75)
    if label:
        ax.text(x, y, label, transform=ax.get_xaxis_transform(), ha=align,
                va="bottom", color=color, fontsize=9.8, weight="bold")


def save(fig, name):
    folder = HERE / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / f"WECC240.{name}.png", dpi=155, facecolor="white")
    plt.close(fig)


def isolation(data, pickup):
    fig, (amps, trip, volts) = plt.subplots(3, 1, figsize=(11, 8.3), sharex=True)
    fig.subplots_adjust(left=0.105, right=0.962, bottom=0.092, top=0.749, hspace=0.21)
    title(fig, "Two terminal trips isolate the fault",
          "The shunt fault stays connected. Both feeds open at the CA230 end, while the source buses remain energized.")
    legend(fig, (*LABELS, "CA230  5004  ·  faulted bus"), (*COLORS, GREEN), (*STYLES, "-"))
    a, b = [trip_time(data, i) for i in range(2)]
    for ax, label, limits in zip((amps, trip, volts),
                                 ("Current  (p.u.)", "Trip command", "Voltage  (p.u.)"),
                                 ((-0.55, 11.8), (-0.06, 1.1), (-0.065, 1.19))):
        panel(ax, label, limits, 310)
        ax.axvspan(a, b, color="#fff3e9", zorder=-1)
        mark(ax, 0, "Fault on" if ax is amps else "")
        mark(ax, a, f"BELL   {a:.0f} ms  " if ax is amps else "", color=BLUE, align="right")
        mark(ax, b, f"  CA230TO   {b:.0f} ms" if ax is amps else "", color=ORANGE, align="left")
    t = time_ms(data)
    for i, color in enumerate(COLORS):
        style = STYLES[i]
        amps.plot(t, signal(data, i, "input_mag"), color=color, ls=style)
        trip.plot(t, signal(data, i, "trip"), color=color, ls=style)
        volts.plot(t, data[f"Bus_{LABELS[i].split()[0]}_Vm"], color=color, ls=style)
    volts.plot(t, data["Bus_CA230_Vm"], color=GREEN)
    for ax, value, label in ((amps, pickup, f"Pickup  {pickup:g}"), (trip, 0.5, "Opening midpoint  0.5")):
        ax.axhline(value, color=GRAY, lw=1.0, ls=":", zorder=1)
        ax.annotate(label, (10, value), xytext=(0, 5), textcoords="offset points", color=GRAY)
    amps.text((a+b)/2, 5.3, "One feed\nremains", fontsize=9, ha="center", color=ORANGE)
    amps.text(252, 5.3, "Both currents\nfall to zero", ha="center", color=INK, weight="bold")
    volts.text(254, 0.22, "Isolated", color=GREEN, ha="center", weight="bold")
    volts.set_xticks(np.arange(0, 301, 50))
    volts.set_xlabel("Time since fault application  (ms)", labelpad=9)
    save(fig, "isolation")


def response(strong, weak, pickup):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.1, right=0.958, bottom=0.12, top=0.716, wspace=0.11, hspace=0.21)
    title(fig, "Lower fault current means a longer trip time",
          "Increasing the fault impedance sixfold delays isolation. Both relay settings stay fixed.")
    legend(fig, ("Strong fault    Z = 0.001 + j0.010 p.u.", "Weaker fault    Z = 0.006 + j0.060 p.u."), (BLUE, ORANGE))
    for i in range(2):
        amps, travel = axes[:, i]
        amps.set_title(LABELS[i], fontsize=12, weight="bold", pad=10, loc="left")
        for ax, label, limits, threshold in ((amps, "Current  (p.u.)", (-0.6, 11.7), pickup),
                                               (travel, "Relay travel", (-0.09, 1.14), 1.0)):
            panel(ax, label if i == 0 else "", limits, 360)
            ax.axhline(threshold, color=GRAY, ls=":", lw=1)
            mark(ax, 0, "")
        for data, color in ((strong, BLUE), (weak, ORANGE)):
            t = time_ms(data)
            when = trip_time(data, i)
            amps.plot(t, signal(data, i, "input_mag"), color=color)
            travel.plot(t, signal(data, i, "x"), color=color)
            mark(travel, when, "", color=color)
            travel.text(when + 6, 0.23, f"{when:.0f} ms", color=color, weight="bold", fontsize=10)
            travel.scatter(when, np.interp(when, t, signal(data, i, "x")), color=color, s=29, zorder=4)
        travel.set_xticks([0, 100, 200, 300])
    fig.text(0.53, 0.046, "Time since fault application  (ms)     •     Markers show the trip command crossing 0.5", ha="center")
    save(fig, "inverse_time")


def reset(temporary, repeated):
    fig, axes = plt.subplots(3, 2, figsize=(11, 8.3), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.1, right=0.96, bottom=0.103, top=0.71, wspace=0.11, hspace=0.19)
    title(fig, "A second fault arrives before travel resets",
          "Both cases start with an 80 ms fault. On the right, the same fault returns after a 40 ms gap and stays applied.")
    legend(fig, LABELS, COLORS, STYLES, fault=True)
    for col, data in enumerate((temporary, repeated)):
        amps, travel, trip = axes[:, col]
        amps.set_title(("Temporary fault", "Repeated fault")[col], fontsize=12, loc="left", weight="bold", pad=10)
        for ax, label, limits, var in ((amps, "Current  (p.u.)", (-0.6, 11.7), "input_mag"),
                                       (travel, "Relay travel", (-0.09, 1.15), "x"),
                                       (trip, "Trip command", (-0.075, 1.12), "trip")):
            panel(ax, label if col == 0 else "", limits, 370)
            ax.axvspan(0, 80, color=FAULT, zorder=-1)
            if col:
                ax.axvspan(120, 370, color=FAULT, zorder=-1)
            for i, color in enumerate(COLORS):
                ax.plot(time_ms(data), signal(data, i, var), color=color, ls=STYLES[i])
        travel.axhline(1.0, color=GRAY, ls=":", lw=1)
        trip.axhline(0.5, color=GRAY, ls=":", lw=1)
        trip.set_xticks([0, 80, 120, 200, 280, 360])
    axes[1, 0].text(210, 0.71, "Travel decays after clearing", color=GRAY, ha="center")
    axes[2, 0].text(210, 0.69, "Neither relay trips", ha="center", weight="bold")
    for i in range(2):
        value = np.interp(120, time_ms(repeated), signal(repeated, i, "x"))
        axes[1, 1].scatter(120, value, s=28, color=COLORS[i], zorder=4)
    axes[1, 1].annotate("Residual travel", (120, 0.24), (163, 0.11), fontsize=9.6, color=GRAY,
                        arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.9))
    for i in range(2):
        when = trip_time(repeated, i)
        axes[2, 1].scatter(when, 0.5, s=30, color=COLORS[i], zorder=4)
        axes[2, 1].text(when + (-6 if i == 0 else 6), (0.62 if i == 0 else 0.27),
                        f"{when-120:.0f} ms", color=COLORS[i], weight="bold", ha="right" if i == 0 else "left")
    fig.text(0.53, 0.037, "Time since first fault  (ms)     •     Trip delays on the right are measured from the second fault", ha="center")
    save(fig, "reset")


if __name__ == "__main__":
    case = monitored_case()
    relays = [d for d in case["devices"] if d["class"] == "InverseTimeRelay"]
    pickup = relays[0]["params"]["pickup"]
    results = {}
    for name in ("permanent", "weaker", "temporary", "repeated"):
        print(f"\nWECC240 {name}", flush=True)
        results[name] = simulate(name, case)
    isolation(results["permanent"], pickup)
    response(results["permanent"], results["weaker"], pickup)
    reset(results["temporary"], results["repeated"])
