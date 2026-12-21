#!/usr/bin/env python3
"""Compare EMT monitor CSVs with published traces and circuit solutions."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parent
SURFACE, INK, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2df"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"


def read(path):
    with path.open() as stream:
        names = stream.readline().strip().split(",")
        data = np.loadtxt(stream, delimiter=",").T
    # Keep the first observation at each repeated event time.
    return dict(zip(names, data[:, np.r_[True, np.diff(data[0]) > 1e-10]]))


def means(t, y, centers, width):
    edges = np.append(centers - width / 2, centers[-1] + width / 2)
    integral = cumulative_trapezoid(y, t, initial=0)
    return np.diff(np.interp(edges, t, integral)) / width


def style_axis(ax):
    ax.set_facecolor(SURFACE)
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9)


def save(fig, name):
    dest = ROOT / name.split(".")[0] / "figures" / f"{name}.png"
    dest.parent.mkdir(exist_ok=True)
    fig.savefig(dest, facecolor=SURFACE)
    plt.close(fig)


def compare(name, title, unit, detail, source, t, y, rt, ref, event=(), points=False):
    """Overlay one channel, comparing only at available reference times."""
    case = name.split(".")[0]
    if rt[0] < t[0] - 1e-9 or rt[-1] > t[-1] + 1e-9 or not np.isfinite(y).all():
        raise ValueError(f"{name} has incomplete monitor data")
    error = np.interp(rt, t, y) - ref
    peak = np.nanargmax(abs(error))
    rmse = np.sqrt(np.nanmean(error**2))
    relative = rmse / np.sqrt(np.nanmean(ref**2))
    worst = abs(error[peak])
    relative_peak = worst / np.nanmax(abs(ref))

    fig, (main, diff) = plt.subplots(2, 1, sharex=True, figsize=(10, 6.2), dpi=170)
    fig.patch.set_facecolor(SURFACE)
    fig.subplots_adjust(left=.095, right=.975, top=.80, bottom=.18, hspace=.34)
    fig.text(.055, .955, title, color=INK, fontsize=15, weight="semibold", va="top")
    fig.text(.055, .896, detail, color=MUTED, fontsize=10, va="top")
    fig.text(.975, .952, case, ha="right", color=INK, fontsize=11, weight="semibold", va="top")
    fig.text(.975, .898, "Adaptive IDA  ·  10⁻³", ha="right", color=MUTED, fontsize=10, va="top")

    low, high = min(min(y), np.nanmin(ref)), max(max(y), np.nanmax(ref))
    span = max(1.16 * (high - low), 2.25 * worst, 1e-12)
    ticks = MaxNLocator(nbins=5).tick_values(0, span)
    for ax, center in [(main, (low + high) / 2), (diff, 0)]:
        style_axis(ax)
        ax.set_ylabel(unit, color=MUTED, fontsize=10)
        ax.set_ylim(center - span / 2, center + span / 2)
        ax.yaxis.set_major_locator(MultipleLocator(ticks[1] - ticks[0]))
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        if len(event) == 2:
            ax.axvspan(*event, color=INK, alpha=.055, lw=0)
        elif event:
            ax.axvline(event[0], color=MUTED, ls=":", lw=1)

    main.set_xlim(t[0], t[-1])
    main.plot(t, y, color=BLUE, lw=1.55, label="GridKit")
    style = dict(ls="none", marker="o", ms=5, mfc=SURFACE, mew=1.5) if points else dict(ls=(0, (4, 2.8)))
    main.plot(rt, ref, color=ORANGE, label=source, lw=1.35, **style)
    main.legend(loc="lower left", bbox_to_anchor=(0, 1.015), frameon=False, ncol=2,
                borderaxespad=0, borderpad=0, handlelength=3.2, fontsize=9.5, labelcolor=INK)
    diff.set_title("GridKit − reference", loc="left", fontsize=10, color=INK, pad=8)
    diff.set_title("Same vertical scale", loc="right", fontsize=9, color=MUTED, pad=8)
    diff.axhline(0, color="#acb2ae", lw=.75)
    diff.plot(rt, error, "o" if points else "-", color=GREEN, lw=1.25, ms=4)
    diff.plot(rt[peak], error[peak], "o", color=GREEN, mfc=SURFACE, mew=1.5, ms=5.5)
    diff.set_xlabel("Time after closing (s)" if case == "ReintegrateRLC" else "Time (s)", color=MUTED)
    fig.text(.095, .042, f"RMSE   {rmse:.3g} {unit}   ({relative:.2%})", fontsize=10, color=INK)
    fig.text(.975, .042, f"Peak error   {worst:.3g} {unit}   ({relative_peak:.2%})   at {rt[peak]:.4g} s",
             fontsize=10, color=INK, ha="right")
    save(fig, name)
    print(f"{name}   RMSE {rmse:.4g} {unit}   peak {worst:.4g} {unit}", flush=True)


def photovoltaic(d, folder):
    t = d["t"]
    dc = read(folder / "ReintegratePV.DC.paper.csv")
    ac = read(folder / "ReintegratePV.AC.paper.csv")
    for key, title, unit, signal, panel in [
        ("i", "Boost inductor current", "kA", d["DcDc_boost_i"], "a"),
        ("vdc", "DC link voltage", "kV", d["Bus_100_v"] - d["Bus_101_v"], "b"),
    ]:
        y = means(t, signal * .001, dc["t"], .01)
        compare(f"ReintegratePV.paper.{key}", title, unit, "Constant irradiance and duty  ·  10 ms means",
                f"Marthi et al., Fig. 3{panel}  ·  digitized", dc["t"], y, dc["t"], dc[key])
    end = t >= 2.9
    for j, phase in enumerate("abc", 1):
        key = "i" + phase
        compare(f"ReintegratePV.paper.{key}", f"Inverter current · phase {phase.upper()}", "kA",
                "Converter side of the LCL filter  ·  final six cycles", "Marthi et al., Fig. 3c  ·  digitized",
                t[end], d[f"Bridge_inverter_i[{j}]"][end] * .001, ac["t"], ac[key])


def charging(name, d, folder, on):
    ref = read(folder / f"{name}.paper.csv")
    t = ref["t"]
    width = t[1] - t[0]
    event, panel = {
        "XFC15.PowerStep": ("Power step at 15 chargers", "9a"),
        "XFC15.VoltageStep": ("Supply voltage step", "10a"),
        "XFC15.POCStep": ("Power step at 10 chargers", "15b"),
    }[name]
    for key, title, unit, signal, figure in [
        ("i", "DC–DC inductor current", "kA", d["DcDc_xfc1A_dc_i"] * .001, panel),
        ("vdc", "DC link voltage", "kV", (d["Bus_100_v"] - d["Bus_101_v"]) * .001, panel),
        ("p", "Charger AC consumption", "MW", -d["Pmu_meter1A_p"] * 1e-6, "10c"),
        ("poc", "Power into the feeders", "MW", d["Pmu_poc_p"] * 1e-6, panel),
    ]:
        if key in ref:
            scope = "Five feeders" if key == "poc" else "Charger 1A"
            detail = f"{scope}  ·  {event.lower()} at {on:g} s  ·  {width * 1000:g} ms means"
            y = means(d["t"], signal, t, width)
            compare(f"{name}.paper.{key}", title, unit, detail, f"Debnath & Choi, Fig. {figure}  ·  digitized",
                    t, y, t, ref[key], (on,))


def pittsburg(name, d, folder, on):
    ref = read(folder / f"{name}.paper.csv")
    fault, figure = ("Three-phase", "16") if "ThreePhase" in name else ("A–B", "17")
    detail = f"{fault} fault  ·  {on:g}–{on + .25:g} s  ·  terminal PMU"
    t = d["t"]
    window = (t >= on - .15 - 1e-9) & (t <= on + .55 + 1e-9)
    for key, title, unit, column, scale, panel in [
        ("v", "Terminal RMS voltage", "kV", "vrms", .001, "a"),
        ("p", "Active power", "MW", "p", 1e-6, "b"),
        ("q", "Reactive power", "Mvar", "q", 1e-6, "c"),
    ]:
        y = d["Pmu_pcc_" + column] * scale
        compare(f"{name}.paper.{key}", title, unit, detail, f"ORNL, Fig. {figure}{panel}  ·  without VSG, digitized",
                t[window], y[window], ref["t"], ref[key], (on, on + .25))
    points = read(folder / f"{name}.ref.csv")
    valid = (points["t"] >= on - .151) & (points["t"] <= on + .601)
    window = (t >= on - .175) & (t <= on + .625)
    compare(f"{name}.phasor.v", "Terminal RMS voltage", "kV", detail, "Phasor solution  ·  half-cycle filter",
            t[window], d["Pmu_pcc_vrms"][window] * .001, points["t"][valid],
            points["Pmu_pcc_vrms"][valid] * .001, (on, on + .25), points=True)


def circuit(t):
    """Exact response of the two branches after closing the 5 V source."""
    def rhs(x):
        u, v, i, j, k, l = x
        total = j + k + l
        bus = 5 - .001 * (total - i)
        return np.array([-i / .012, total / .01, (u - bus - .05 * i) / .0045,
                         *((bus - v - 1.5 * total) / np.array([.0096, .0036, .1]))])

    matrix = np.array([rhs(e) - rhs(np.zeros(6)) for e in np.eye(6)]).T
    steady = np.array([5, 5, 0, 0, 0, 0])
    u, v, i, j, k, l = np.stack([steady - expm(matrix * s) @ steady for s in t]).T
    return u, v, j + k + l - i, i, j, k, l


def battery(name, d, folder, on):
    after = d["t"] >= on - 1e-10
    t = d["t"][after] - on
    fields = [
        ("v1", "12 mF capacitor voltage", "V", "Bus_1_v"),
        ("v2", "10 mF capacitor voltage", "V", "Bus_2_v"),
        ("battery", "Battery current", "A", "VoltageSource_battery_i"),
        ("i21", "4.5 mH inductor current", "A", "LineLumped_L21_i12"),
        ("i43a", "9.6 mH inductor current", "A", "LineLumped_L43_i12[1]"),
        ("i43b", "3.6 mH inductor current", "A", "LineLumped_L43_i12[2]"),
        ("i43c", "100 mH inductor current", "A", "LineLumped_L43_i12[3]"),
    ]
    intervals = {"100us": ("100 µs", "ab"), "1ms": ("1 ms", "cd"), "10ms": ("10 ms", "ef")}
    step = name.split(".")[1]
    detail = f"5 V battery  ·  {intervals[step][0]} monitor interval"
    exact = circuit(t)
    for (key, title, unit, column), ref in zip(fields, exact):
        if step == "100us" or unit == "V":
            compare(f"{name}.{key}", title, unit, detail, "Analytical circuit solution", t, d[column][after], t, ref)
    if step == "100us":
        voltages(t, [d[key][after] for key in ("Bus_1_v", "Bus_2_v")], exact)
        for interval, (dt, panels) in intervals.items():
            tag = f"ReintegrateRLC.{interval}"
            ref = read(folder / f"{tag}.paper.csv")
            for (key, title, unit, column), panel in zip(fields, panels):
                compare(f"{tag}.paper.{key}", title, unit, f"100 µs monitor interval  ·  published Euler step {dt}",
                        f"Marthi et al., Fig. 5{panel}  ·  digitized", t, d[column][after], ref["t"], ref[key])



def panels(rows, case, title, description):
    fig, axes = plt.subplots(rows, 2, sharex="col", figsize=(11, 1.8 * rows + 1.55), dpi=160, squeeze=False)
    height = fig.get_figheight()
    fig.patch.set_facecolor(SURFACE)
    fig.subplots_adjust(left=.078, right=.975, top=1 - 1.12 / height, bottom=.62 / height, hspace=.53, wspace=.22)
    fig.text(.06, 1 - .18 / height, title, color=INK, fontsize=15, weight="semibold", va="top")
    fig.text(.06, 1 - .53 / height, description, color=MUTED, fontsize=10, va="top")
    fig.text(.975, 1 - .2 / height, case, ha="right", color=INK, fontsize=11, weight="semibold", va="top")
    fig.text(.975, 1 - .53 / height, "Adaptive IDA  ·  10⁻³", ha="right", color=MUTED, fontsize=10, va="top")
    for ax in axes.flat:
        style_axis(ax)
        ax.margins(x=0, y=.13)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    return fig, axes


def event_response(name, d, on):
    case, scene = name.split(".")
    mars = case == "MARSPittsburg"
    title = {"ThreePhaseFault": "Three-phase fault", "LineToLineFault": "A–B fault",
             "PowerStep": "Power step at 15 chargers", "POCStep": "Power step at 10 chargers",
             "VoltageStep": "Supply voltage step"}[scene]
    t = d["t"]
    if mars:
        detail = f"Pittsburg  ·  fault commanded from {on:g} to {on + .25:g} s"
        signals = [("Terminal RMS voltage (kV)", d["Pmu_pcc_vrms"] * .001),
                   ("Active power (MW)", d["Pmu_pcc_p"] * 1e-6),
                   ("Reactive power (Mvar)", d["Pmu_pcc_q"] * 1e-6)]
        window = (t >= on - .15) & (t <= on + .55)
        device = "plant"
    else:
        detail = f"Five feeders  ·  charger 1A  ·  step at {on:g} s"
        signals = [("Power into feeders (MW)", d["Pmu_poc_p"] * 1e-6),
                   ("Charger terminal voltage (V RMS)", d["Pmu_meter1A_vrms"]),
                   ("Charger consumption (MW)", -d["Pmu_meter1A_p"] * 1e-6)]
        window = slice(None)
        device = "xfc1A"
    fig, axes = panels(3, case, title, detail)
    for ax, (label, values) in zip(axes[:, 0], signals):
        ax.set_title(label, loc="left", fontsize=10, color=INK)
        ax.plot(t[window], values[window], color=BLUE, lw=1.3)
        if mars:
            ax.axvspan(on, on + .25, color=INK, alpha=.055, lw=0)
        else:
            ax.axvline(on, color=MUTED, ls=":", lw=1)
    zoom = (t >= on - .0003 - 1e-9) & (t <= on + .0005 + 1e-9)
    signals = [("Upper switch, DC–DC stage", d[f"DcDc_{device}_dc_s"][zoom]),
               ("Inductor current (A)", d[f"DcDc_{device}_dc_i"][zoom]),
               ("DC link voltage (kV)", (d["Bus_100_v"][zoom] - d["Bus_101_v"][zoom]) * .001)]
    for ax, (label, values) in zip(axes[:, 1], signals):
        ax.set_title(label, loc="left", fontsize=10, color=INK)
        ax.plot((t[zoom] - on) * 1000, values, color=BLUE, lw=1.2, marker="o", ms=2.2)
        ax.axvline(0, color=MUTED, ls=":", lw=1)
    axes[-1, 0].set_xlabel("Time (s)", color=MUTED)
    axes[-1, 1].set_xlabel("Time from command (ms)", color=MUTED)
    save(fig, name)


def charger_controls(power, voltage):
    fig, axes = panels(3, "XFC15", "Charger 1A controls", "One carrier period per sample  ·  200 µs means on a 15 MVA base")
    waves, phases = panels(1, "XFC15", "Filter capacitor voltages", "Charger 1A  ·  one 60 Hz cycle on each side of the command")
    for j, (event, d) in enumerate([("Power step", power), ("Voltage step", voltage)]):
        t = d["t"]
        on = .2
        centers = np.arange(.0001, .4, .0002)
        for ax, (label, key, scale) in zip(axes[:, j], [
            ("Charging power (kW)", "DcPowerControl_xfc1A_power_p", -15000),
            ("Upper switch duty", "DcPowerControl_xfc1A_power_duty", 1),
            ("Active current order (p.u.)", "DcLinkControl_xfc1A_link_ipcmd", 1),
        ]):
            ax.set_title(f"{event}  ·  {label}" if ax == axes[0, j] else label, loc="left", fontsize=10)
            ax.plot(centers, means(t, d[key] * scale, centers, .0002), color=BLUE, lw=1.25)
            ax.axvline(on, color=MUTED, ls=":", lw=1)
        axes[-1, j].set_xlabel("Time (s)", color=MUTED)
        ax = phases[0, j]
        ax.set_title(f"{event}  ·  voltage (V)", loc="left", fontsize=10)
        mask = abs(t - on) <= 1 / 60
        for k, color in enumerate([BLUE, ORANGE, GREEN], 1):
            ax.plot((t[mask] - on) * 1000, d[f"Bridge_xfc1A_vo[{k}]"][mask], color=color, lw=1.1, label="ABC"[k - 1])
        ax.legend(frameon=False, ncol=3, bbox_to_anchor=(1, 1.28), loc="upper right", borderaxespad=0, fontsize=9)
        ax.axvline(0, color=MUTED, ls=":", lw=1)
        ax.set_xlabel("Time from command (ms)", color=MUTED)
    save(fig, "XFC15.Controls")
    save(waves, "XFC15.FilterVoltages")


def voltages(t, d, exact):
    fig, axes = panels(1, "ReintegrateRLC", "Battery energization", "5 V source  ·  monitor interval 100 µs")
    for j, (cap, limit) in enumerate([("12 mF", .5), ("10 mF", .1)]):
        ax = axes[0, j]
        ax.set_title(f"{cap} capacitor (V)", loc="left", fontsize=10)
        ax.plot(t * 1000, d[j], color=BLUE, lw=1.5, label="GridKit")
        ax.plot(t * 1000, exact[j], color=ORANGE, ls="--", lw=1.2, label="Analytical")
        ax.set_xlim(0, limit * 1000)
        ax.set_xlabel("Time after closing (ms)", color=MUTED)
        ax.legend(frameon=False, ncol=2, bbox_to_anchor=(1, 1.28), loc="upper right", borderaxespad=0, fontsize=9)
    save(fig, "ReintegrateRLC.voltages")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="+", help="Monitor CSVs from the EMT examples")
    args = parser.parse_args()
    steps = {}
    for file in args.files:
        case = file.stem.split(".")[0]
        folder = ROOT / case
        solver = json.loads((folder / file.with_suffix(".solver.json").name).read_text())
        data = read(file)
        if abs(data["t"][-1] - solver["tmax"]) > 1e-9:
            raise ValueError(f"Incomplete simulation in {file}")
        if case == "ReintegratePV":
            photovoltaic(data, folder / "reference")
        else:
            plot = {"MARSPittsburg": pittsburg, "XFC15": charging, "ReintegrateRLC": battery}[case]
            on = solver["events"][0]["time"]
            plot(file.stem, data, folder / "reference", on)
            if case in ("XFC15", "MARSPittsburg"):
                event_response(file.stem, data, on)
            if file.stem in ("XFC15.PowerStep", "XFC15.VoltageStep"):
                steps[file.stem] = data
    if len(steps) == 2:
        charger_controls(steps["XFC15.PowerStep"], steps["XFC15.VoltageStep"])


if __name__ == "__main__":
    main()
