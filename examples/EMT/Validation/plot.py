#!/usr/bin/env python3
"""Plot GridKit monitor signals and the corresponding PSCAD references."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from reference import means, powers, read, samples

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e3e2df"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"

# Monitor column, filename suffix, quantity, display unit and scale from SI.
FIELDS = {
    "Bus_1_v": ("v1", "12 mF capacitor voltage", "V", 1),
    "Bus_2_v": ("v2", "10 mF capacitor voltage", "V", 1),
    "VoltageSource_battery_i": ("battery", "Battery current", "A", 1),
    "LineLumped_L21_i12": ("i21", "4.5 mH inductor current", "A", 1),
    "LineLumped_L43_i12[1]": ("i43a", "9.6 mH inductor current", "A", 1),
    "LineLumped_L43_i12[2]": ("i43b", "3.6 mH inductor current", "A", 1),
    "LineLumped_L43_i12[3]": ("i43c", "100 mH inductor current", "A", 1),
    "vpv": ("vpv", "PV array voltage", "V", 1),
    "DcDc_boost_i": ("boost", "Boost inductor current", "A", 1),
    "Bridge_inverter_vo[1]": ("vo", "Filter capacitor voltage · phase A", "V", 1),
    "Bridge_inverter_ig[1]": ("ig", "Grid current · phase A", "A", 1),
    "Pmu_gen1_p": ("gen1", "Active power · source 1", "MW", 1e-6),
    "Pmu_gen65_p": ("gen65", "Active power · source 65", "MW", 1e-6),
    "Pmu_pcc_vrms": ("vrms", "Terminal RMS voltage", "kV", 1e-3),
    "Pmu_pcc_p": ("p", "AC active power", "MW", 1e-6),
    "Pmu_pcc_q": ("q", "AC reactive power", "Mvar", 1e-6),
    "pdc": ("pdc", "DC input power", "MW", 1e-6),
    "Bus_3_v[1]": ("va", "Terminal voltage · phase A", "kV", 1e-3),
    "Mmc_plant_i[1]": ("ia", "Injected current · phase A", "A", 1),
    "Mmc_plant_il[1]": ("upperPVI", "PV inductor current · upper arm A", "A", 1),
    "Mmc_plant_il[2]": ("upperStorageI", "Storage inductor current · upper arm A", "A", 1),
    "Mmc_plant_idc": ("idc", "DC rail current", "A", 1),
    "Mmc_plant_vavg[1]": ("vavg", "Mean cell voltage · upper arm A", "V", 1),
    "Pmu_meter1A_vrms": ("vrms", "Charger RMS voltage · 1A", "V", 1),
    "Pmu_meter1A_p": ("p", "AC consumption · charger 1A", "MW", -1e-6),
    "Pmu_poc_p": ("feeders", "Power into the feeders", "MW", 1e-6),
    "Bridge_xfc1A_vo[1]": ("vo", "Filter capacitor voltage · charger 1A, phase A", "V", 1),
    "DcDc_xfc1A_dc_i": ("i", "Inductor current · charger 1A", "A", 1),
    "Pmu_ds1_poc_p": ("p", "Feeder demand · bus 97", "MW", 1e-6),
    "LineLumped_ds1_main_i12[1]": ("ia", "Feeder current · bus 97, phase A", "A", 1),
    "DcDc_ds15_xfc1A_dc_i": ("i", "Inductor current · bus 8, charger 1A", "A", 1),
    "DcDc_ds1_xfc1A_dc_i": ("i1", "Inductor current · bus 5, charger 1A", "A", 1),
    "vdc": ("vdc", "DC link voltage", "V", 1),
    "vdc1": ("vdc1", "DC link voltage · bus 5, charger 1A", "V", 1),
    "v": ("v", "Feeder voltage magnitude · bus 8", "kV", 1e-3),
    "i": ("i", "Feeder current magnitude · bus 8", "A", 1),
}
for j, phase in enumerate("ABC", 1):
    FIELDS[f"Bridge_inverter_i[{j}]"] = ("i" + phase.lower(), f"Inverter current · phase {phase}", "A", 1)
    FIELDS[f"Bus_1502_v[{j}]"] = ("v" + phase.lower(), f"Feeder voltage · bus 8, phase {phase}", "kV", 1e-3)
    FIELDS[f"Mmc_plant_ic[{j}]"] = ("ic" + phase.lower(), f"Circulating current · phase {phase}", "A", 1)
for arm, side in enumerate(("upper", "lower")):
    for j, kind in [(1, "PV"), (112, "Storage"), (149, "Normal")]:
        FIELDS[f"Mmc_plant_vc[{arm * 250 + j}]"] = (
            side + kind, f"{kind} cell voltage · {side} arm A", "V", 1)


def draw(path, title, study, x, gridkit, pscad, unit, events=(), labels=None):
    error = gridkit - pscad
    peak = np.argmax(np.abs(error))
    rmse = np.sqrt(np.mean(error**2))
    maximum = abs(error[peak])

    def metric(value, base):
        relative = f"  ({100 * value / base:.3g}%)" if base else ""
        return f"{value:.4g} {unit}{relative}"

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(10, 6), sharex=True, dpi=150)
    fig.patch.set_facecolor(SURFACE)
    fig.subplots_adjust(left=0.10, right=0.97, bottom=0.21 if labels else 0.18, top=0.81, hspace=0.30)
    fig.text(0.05, 0.95, title, va="top", fontsize=15, fontweight="semibold", color=INK)
    count = f"{len(x):,} " + ("terminals" if labels else "samples")
    fig.text(0.05, 0.89, f"{study}   ·   {count}", color=MUTED, fontsize=10)
    for ax in (top, bottom):
        ax.set_facecolor(SURFACE)
        ax.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(GRID)
        ax.tick_params(colors=MUTED, labelsize=9, length=3)
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        if len(events) == 2:
            ax.axvspan(*events, color=INK, alpha=0.05, lw=0)
        elif events and x[0] < events[0] < x[-1]:
            ax.axvline(events[0], color=MUTED, lw=0.9, ls=":")
    top.set_ylabel(unit, color=MUTED)
    bottom.set_ylabel(f"Difference ({unit})", color=MUTED)
    if labels:
        top.plot(x, gridkit, "o", color=BLUE, ms=6, label="GridKit")
        top.plot(x, pscad, "x", color=ORANGE, ms=7, mew=1.6, label="PSCAD")
        bottom.plot(x, error, "o", color=GREEN, ms=4)
        bottom.set_xticks(x, labels, rotation=55 if len(x) > 12 else 0)
        bottom.set_xlim(-0.6, len(x) - 0.4)
        location = ("bus " if "sources" in title else "branch ") + labels[peak]
    else:
        top.plot(x, gridkit, color=BLUE, lw=1.5, label="GridKit")
        top.plot(x, pscad, color=ORANGE, lw=1.25, ls=(0, (4, 2)), label="PSCAD")
        bottom.plot(x, error, color=GREEN, lw=1.15)
        bottom.set_xlim(x[0], x[-1])
        bottom.set_xlabel("Time (s)", color=MUTED)
        bottom.ticklabel_format(axis="x", useOffset=False)
        location = f"{x[peak]:g} s"
    top.legend(loc="lower right", bbox_to_anchor=(1.01, 1.05), ncol=2, frameon=False, fontsize=10)
    bottom.set_title("GridKit − PSCAD", loc="left", fontsize=10, color=INK, pad=6)
    bottom.axhline(0, lw=0.75, color=MUTED, zorder=1)
    bottom.plot(x[peak], error[peak], "o", ms=7, mfc=SURFACE, mec=GREEN, mew=1.6, clip_on=False)
    low, high = min(gridkit.min(), pscad.min()), max(gridkit.max(), pscad.max())
    mid = (low + high) / 2
    half = 1.12 * max((high - low) / 2, maximum, abs(mid) * 1e-9, 1e-12)
    top.set_ylim(mid - half, mid + half)
    bottom.set_ylim(-half, half)
    rms = metric(rmse, np.sqrt(np.mean(pscad**2)))
    largest = metric(maximum, np.max(np.abs(pscad)))
    fig.text(0.05, 0.04, f"RMSE   {rms}", color=INK, fontsize=10)
    fig.text(0.97, 0.04, f"Peak error   {largest}   at {location}", color=INK, fontsize=10, ha="right")
    fig.savefig(path)
    plt.close(fig)
    print(f"{path.name}   RMSE {rms}   peak {largest} at {location}")


def terminal_plots(folder, stem, case, monitor, reference):
    actual = powers(case, monitor, False)
    with reference.open() as stream:
        expected = {row["terminal"]: complex(float(row["p"]), float(row["q"])) for row in csv.DictReader(stream)}
    for group, source in [("Sources", True), ("Branches", False)]:
        keys = [k for k in expected if k.startswith("gen") == source]
        labels = [k.removeprefix("gen") for k in keys]
        for field, title, unit, part in [("p", "Active power", "MW", np.real), ("q", "Reactive power", "Mvar", np.imag)]:
            path = folder / f"{stem}.{group}.{field}.png"
            series = [part([values[k] for k in keys]) * 1e-6 for values in (actual, expected)]
            draw(path, f"{title} · {group.lower()}", f"{stem}   ·   final six cycles",
                 np.arange(len(keys)), *series, unit, labels=labels)


def plot(solver, folder):
    spec = json.loads(solver.read_text())
    output = solver.parent / spec["output_file"]
    folder.mkdir(parents=True, exist_ok=True)
    stem = output.stem
    ref = solver.parent / "reference"
    events = [e["time"] for e in spec["events"]]
    groups = [stem]
    if stem.startswith("XFC15."):
        groups = [stem + suffix for suffix in (".vrms", ".p", ".dc", ".pwm")]
    elif stem.startswith("XFC150."):
        groups = ["XFC150.Bergeron" if stem.endswith("Bergeron") else "XFC150.Pi"]
    elif stem == "XFC300.Grouped":
        groups = ["XFC300.OneCycle"]
    elif stem == "ReintegratePV":
        groups = [stem + ".dc", stem + ".ac"]
    elif stem.startswith("MARSReduced"):
        groups.append(stem + ".steady")
    references = {group: read(ref / f"{group}.ref.csv") for group in groups}
    columns = None
    if stem == "MARSPittsburg.Cells":
        columns = [k for k in references[stem] if k != "t"]
    monitor = read(output, columns)
    if abs(monitor["t"][-1] - spec["tmax"]) > 1e-9:
        raise ValueError(f"Incomplete simulation in {output}")
    if stem.startswith("IEEE"):
        case = json.loads((solver.parent / spec["system_model_file"]).read_text())
        terminal_plots(folder, stem, case, monitor, ref / f"{stem}.power.ref.csv")

    if stem.startswith(("ReintegratePV", "XFC15.", "MARSReduced")):
        monitor["vdc"] = monitor["Bus_100_v"] - monitor["Bus_101_v"]
        if stem == "ReintegratePV":
            monitor["vpv"] = monitor["Bus_200_v"] - monitor["Bus_101_v"]
        if stem.startswith("MARSReduced"):
            monitor["pdc"] = monitor["vdc"] * monitor["Mmc_plant_idc"]
    if stem.startswith("XFC300."):
        monitor["vdc"] = monitor["Bus_3630_v"] - monitor["Bus_3631_v"]
        monitor["vdc1"] = monitor["Bus_3000_v"] - monitor["Bus_3001_v"]
        if stem.endswith("Fault"):
            monitor["v"] = np.linalg.norm([monitor[f"Bus_1502_v[{j}]"] for j in (1, 2, 3)], axis=0)
            phases = [monitor[f"LineLumped_ds15_main_i12[{j}]"] / 6 for j in (1, 2, 3)]
            monitor["i"] = np.linalg.norm(phases, axis=0) / np.sqrt(3)

    labels = {
        "PowerStep": "Power step", "VoltageStep": "Voltage step", "SteadyState": "Steady state",
        "OneCycle": "First cycle", "LineToLineFault": "A–B fault", "ThreePhaseFault": "Three-phase fault",
        "100us": "100 µs", "10ms": "10 ms", "1ms": "1 ms",
    }
    for group, expected in references.items():
        study = " · ".join(labels.get(part, part) for part in stem.split("."))
        t = expected["t"]
        if group.endswith(".dc") or group in ("XFC300.SteadyState", "XFC300.PowerStep"):
            width = 0.01 if stem == "ReintegratePV" else 0.001
            data = means({k: monitor[k] for k in expected}, width, spec["tmax"])
            study += f"   ·   {1000 * width:g} ms means"
        else:
            data = monitor
        actual = samples({k: data[k] for k in expected}, t)
        for key in expected:
            if key == "t":
                continue
            tag, title, unit, scale = FIELDS[key]
            if group.endswith(".pwm"):
                tag += ".pwm"
            if stem.startswith("XFC300.") and key == "vdc":
                title += " · bus 8, charger 1A"
            draw(folder / f"{stem}.{tag}.png", title, study, t, actual[key] * scale, expected[key] * scale,
                 unit, events)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path, help="Solver JSON from the completed run's build directory")
    parser.add_argument("--dir", type=Path, help="PNG folder (default: beside the output CSV)")
    args = parser.parse_args()
    plot(args.solver, args.dir or args.solver.parent)
