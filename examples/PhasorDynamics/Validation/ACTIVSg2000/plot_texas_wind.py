"""Plot the 90-minute Texas wind replay from the ACTIVSg2000 build directory."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

INK, MUTED, GRID = "#172f45", "#435b71", "#dae2e7"
REGIONS = {
    "midland_ms": ("Midland", "#2564b2"),
    "victoria_ms": ("Victoria", "#10796c"),
    "corpus_christi_ms": ("Corpus Christi", "#bd4b18"),
}
FOLDER = Path(__file__).resolve().parent / "figures" / "TexasWind"


def panels(title, subtitle, headings):
    fig, axes = plt.subplots(len(headings), figsize=(11, 8.6), sharex=True)
    fig.subplots_adjust(left=0.092, right=0.96, top=0.831, bottom=0.105, hspace=0.58)
    fig.text(0.056, 0.948, title, color=INK, size=20, weight="bold")
    fig.text(0.056, 0.908, subtitle, color=MUTED, size=11)
    for ax, heading in zip(axes, headings):
        ax.set_title(heading, loc="left", color=INK, size=11, weight="bold", pad=10)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(length=0, colors=MUTED, labelsize=9, pad=6)
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.set_xticks(np.arange(0, 91, 10))
        ax.set_xlim(0, 90)
    axes[-1].set_xlabel("Minutes since 00:10 UTC on 29 March 2024", color=INK, labelpad=9)
    return fig, axes


def save(fig, name, note):
    for ax in fig.axes:
        if ax.get_legend_handles_labels()[1]:
            ax.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=3, fontsize=9,
                      columnspacing=1.3, frameon=False, borderaxespad=0)
    fig.text(0.092, 0.023, note, size=9, color=MUTED)
    FOLDER.mkdir(parents=True, exist_ok=True)
    fig.savefig(FOLDER / f"ACTIVSg2000.{name}.png", dpi=180)
    plt.close(fig)


def plot():
    solver = json.loads(Path("TexasWind.solver.json").read_text())
    case = json.loads(Path(solver["system_model_file"]).read_text())
    source, = solver["inputs"]
    samples = np.genfromtxt(source["file_name"], delimiter=",", names=True)
    with Path(solver["output_file"]).open() as stream:
        names = next(csv.reader(stream))
        values = np.loadtxt(stream, delimiter=",")
    data = dict(zip(names, values.T))
    t = data["t"] / 60
    expected = np.arange(0, solver["tmax"] + solver["dt_monitor"], solver["dt_monitor"])
    if not np.isfinite(values).all() or not np.array_equal(data["t"], expected):
        raise ValueError("Incomplete or nonfinite simulation")

    devices = {d["id"]: d for d in case["devices"]}
    base = case["params"]["va_base"] / 1e6
    hz = case["params"]["freq_base"]
    machines = [d for d in devices.values() if d["class"] in ("Genrou", "Gensal")]
    weights = [d["params"]["H"] * d["params"]["mva"] for d in machines]
    speeds = [data[f"{d['class']}_{d['id']}_omega"] for d in machines]
    coi = hz * (1 + np.average(speeds, axis=0, weights=weights))
    sync = base * sum(data[f"{d['class']}_{d['id']}_p"] for d in machines)
    wind = base * sum(v for k, v in data.items() if k.endswith("_pbranch"))
    groups = [d for d in devices.values() if d["class"] == "Aerodynamics"]
    fleet = f"ACTIVSg2000    /    {len(groups)} wind plants    /    {len(machines)} synchronous machines"

    overview, (weather, plants, generation) = panels(
        "Texas wind and generation", fleet, ["Wind speed (m/s)", "Regional wind output (MW)",
                                            "Change from initial generation (MW)"])
    controls, (speed, pitch, output) = panels(
        "Turbine response by region", "Plant averages weighted by turbine count",
        ["Rotor speed (p.u.)", "Blade pitch (degrees)", "Electrical output per turbine (MW)"])
    frequency, (grid, meters, rotors) = panels(
        "Frequency across the grid", fleet, ["Grid frequency (Hz)", "Local PMU minus grid average (mHz)",
                                            "Machine speed relative to grid average (mHz)"])

    for column, (name, color) in REGIONS.items():
        signal = source["signal_map"][column]
        group = [d for d in groups if d["ports"]["windspeed"] == signal]
        buses = [d["id"].split("_")[0] for d in group]
        count = [d["params"]["turbines"] for d in group]

        def traces(key):
            return np.array([data[key.format(bus)] for bus in buses])

        line = data[f"Aerodynamics_{group[0]['id']}_windspeed"]
        for device in group:
            observed = data[f"Aerodynamics_{device['id']}_windspeed"]
            np.testing.assert_allclose(observed[np.searchsorted(data["t"], samples["t"])], samples[column],
                                       rtol=0, atol=1e-8)
        weather.plot(t, line, color=color, label=name, lw=1.7)
        weather.scatter(samples["t"] / 60, samples[column], color=color, s=12, zorder=3)
        mw = base * traces("Regcb_{}_wind_rotor_regcb_pbranch").sum(axis=0)
        plants.plot(t, mw, color=color, lw=1.8)
        output.plot(t, mw / sum(count), color=color, lw=1.8)
        omega = np.average(traces("Wtgta_{}_wind_rotor_wtgta_tspeed"), axis=0, weights=count)
        theta = np.average(traces("Wtgptb_{}_wind_rotor_wtgptb_pitch"), axis=0, weights=count)
        speed.plot(t, 1 + omega, color=color, lw=1.7, label=name)
        pitch.plot(t, theta, color=color, lw=1.7)
        delta = 1e3 * (hz * traces("Pmu_{}_pmu_freq") - coi)
        meters.fill_between(t, delta.min(axis=0), delta.max(axis=0), color=color, alpha=0.14)
        meters.plot(t, delta.mean(axis=0), label=name, color=color, lw=1.2)
        print(f"{name}    {len(buses)} plants, {sum(count)} turbines, {mw[0]:.2f} to {mw[-1]:.2f} MW")

    generation.plot(t, wind - wind[0], color="#10796c", lw=2, label="Wind")
    generation.plot(t, sync - sync[0], color=INK, lw=2, label="Synchronous")
    save(overview, "generation", "Dots show five-minute ASOS observations. The curves use PCHIP interpolation. "
         "Airport winds are applied directly to the turbines.")
    save(controls, "turbines", "The horizontal portions near zero pitch show where the blades have reached the lower pitch limit.")

    grid.plot(t, coi, color=INK, lw=1.9, label="Inertia-weighted average")
    deadband = next(d["params"]["fdbd2"] for d in devices.values() if d["class"] == "Repce")
    grid.axhline(hz * (1 - deadband), color="#bd4b18", ls=":", lw=1.4, label="REPCE underfrequency threshold")
    nadir = np.argmin(coi)
    grid.scatter(t[nadir], coi[nadir], color=INK, s=30, zorder=3)
    grid.text(0.99, 0.91, f"Minimum   {coi[nadir]:.5f} Hz at {t[nadir]:.1f} min",
              color=INK, size=10, transform=grid.transAxes, ha="right", va="top")
    deviation = 1e3 * (hz * (1 + np.array(speeds)) - coi)
    low, lower, upper, high = np.percentile(deviation, [0, 5, 95, 100], axis=0)
    rotors.fill_between(t, low, high, color="#b7d1eb", label="Full range")
    rotors.fill_between(t, lower, upper, color="#2564b2", label="5th–95th percentile")
    save(frequency, "frequency", "The PMU lines show regional means. Shading spans all local measurements in each region.")
    print(f"Grid minimum {coi[nadir]:.7f} Hz at {t[nadir]:.2f} min, final {coi[-1]:.7f} Hz")
    print(f"Wind change {wind[-1]-wind[0]:.3f} MW, synchronous change {sync[-1]-sync[0]:.3f} MW")
    state = json.loads(Path(solver["state_file"]).read_text())
    power_balance(case, state, data, t, machines, wind, sync)
    voltage(case, data, t)


def power_balance(case, state, data, t, machines, wind, sync):
    base = case["params"]["va_base"] / 1e6
    buses = {b["number"]: b["name"] for b in case["buses"]}
    load = np.zeros_like(t)
    for device in case["devices"]:
        if device["class"] != "LoadZIP" or not state["devices"][device["id"]]["in_service"]:
            continue
        current = state["devices"][device["id"]]
        bus = device["ports"]["bus"]
        voltage = state["buses"][str(bus)]
        vr, vi = voltage["Vr"], voltage["Vi"]
        p = -base * (vr * current["ir"] + vi * current["ii"])
        ratio = data[f"Bus_{buses[bus]}_Vm"] / np.hypot(vr, vi)
        alpha_i, alpha_p = device["params"]["alphaI"], device["params"]["alphaP"]
        load += p * ((1 - alpha_i - alpha_p) * ratio**2 + alpha_i * ratio + alpha_p)
    loss = wind + sync - load

    fig, (governors, units, network) = panels(
        "How the system balanced the wind change", "Changes from the initial dispatch    /    Primary governor response",
        ["Synchronous generation (MW)", "Output change (% of MVA rating)", "Demand and network losses (MW)"])
    changes = []
    for kind, color in (("Tgov1", "#2564b2"), ("Hygov", "#10796c")):
        signals = {d["ports"]["pmech"] for d in case["devices"] if d["class"] == kind}
        group = [d for d in machines if d["ports"]["pmech"] in signals]
        mw = base * np.array([data[f"{d['class']}_{d['id']}_p"] for d in group])
        delta = mw - mw[:, :1]
        total = delta.sum(axis=0)
        label = f"{kind.upper()}  {total[-1]:+,.1f} MW at 90 min"
        governors.plot(t, total, color=color, lw=1.8, label=label)
        ratings = np.array([d["params"]["mva"] for d in group])
        changes.extend(100 * delta / ratings[:, None])
    low, p5, median, p95, high = np.percentile(changes, [0, 5, 50, 95, 100], axis=0)
    units.fill_between(t, low, high, color="#dfebf5", label="Full range")
    units.fill_between(t, p5, p95, color="#8eb8df", label="5th–95th percentile")
    units.plot(t, median, color=INK, label="Median", lw=1.5)
    network.plot(t, load - load[0], label="Load", color="#bd4b18", lw=1.8)
    network.plot(t, loss - loss[0], label="Losses", color="#2564b2", lw=1.8)
    network.plot(t, (load + loss) - (load[0] + loss[0]), label="Combined", color=INK, lw=1.5, ls="--")
    save(fig, "balance", "Demand follows the ZIP load equations at each bus. Network losses are inferred from generation minus demand.")
    print(f"Demand change {load[-1]-load[0]:.3f} MW, loss change {loss[-1]-loss[0]:.3f} MW")


def voltage(case, data, t):
    buses = case["buses"]
    vm = np.array([data[f"Bus_{b['name']}_Vm"] for b in buses])
    change = vm - vm[:, :1]
    peak = np.argmax(np.abs(change), axis=1)
    excursion = change[np.arange(len(buses)), peak]
    low, p5, median, p95, high = np.percentile(vm, [0, 5, 50, 95, 100], axis=0)
    fig = plt.figure(figsize=(11, 9.1))
    fig.text(0.056, 0.944, "Voltage across the Texas network", color=INK, size=21, weight="bold")
    fig.text(0.056, 0.903, f"ACTIVSg2000    /    {len(buses):,} buses    /    "
             f"Observed range   {vm.min():.4f} to {vm.max():.4f} p.u.", color=MUTED, size=11)
    band = fig.add_axes([0.092, 0.656, 0.86, 0.164])
    band.fill_between(t, low, high, color="#dfebf5", label="Full range")
    band.fill_between(t, p5, p95, color="#8eb8df", label="5th–95th percentile")
    band.plot(t, median, color=INK, lw=1.5, label="Median")
    band.plot(t, low, color="#477ba5", lw=0.9)
    band.plot(t, high, color="#477ba5", lw=0.9)
    band.set_title("Bus voltage (p.u.)", loc="left", color=INK, fontsize=11, weight="bold", pad=9)
    band.legend(loc="lower right", bbox_to_anchor=(1, 1.02), ncol=3, frameon=False,
                fontsize=9, columnspacing=1.3, borderaxespad=0)
    band.set_xticks(np.arange(0, 91, 10))
    band.set_xlim(0, 90)
    band.set_xlabel("Elapsed time (min)", color=MUTED, labelpad=6)
    band.spines[["top", "left", "right"]].set_visible(False)
    band.spines["bottom"].set_color(GRID)
    band.set_axisbelow(True)
    band.grid(axis="y", color=GRID)
    band.tick_params(length=0, colors=MUTED, labelsize=9, pad=6)

    fig.text(0.092, 0.55, "Largest voltage change at each bus (p.u.)", color=INK, fontsize=11, weight="bold")
    network = fig.add_axes([0.08, 0.065, 0.61, 0.46])
    xy = {b["number"]: (b["extension"]["longitude"], b["extension"]["latitude"]) for b in buses}
    lines = [(xy[d["ports"]["bus1"]], xy[d["ports"]["bus2"]])
             for d in case["devices"] if d["class"] == "Branch"]
    network.add_collection(LineCollection(lines, colors="#ced8df", linewidths=0.52, zorder=0))
    order = np.argsort(abs(excursion))
    limit = np.max(abs(excursion))
    x, y = np.array(list(xy.values()))[order].T
    dots = network.scatter(x, y, c=excursion[order], s=8 + 40 * abs(excursion[order]) / limit,
                           cmap="RdBu_r", vmin=-limit, vmax=limit, linewidths=0.25, edgecolors="white")
    network.set_aspect(1 / np.cos(np.radians(y.mean())))
    network.set_axis_off()
    scale = fig.colorbar(dots, cax=fig.add_axes([0.134, 0.058, 0.49, 0.013]), orientation="horizontal")
    scale.outline.set_visible(False)
    scale.ax.tick_params(colors=MUTED, length=0, labelsize=9)
    fig.text(0.704, 0.469, "Largest excursions", fontsize=11, weight="bold", color=INK)
    for row, i in enumerate(order[:-6:-1]):
        pos = 0.417 - row * 0.075
        name = buses[i]["name"].rstrip(" 0123456789").title()
        fig.text(0.704, pos, f"{buses[i]['number']}    {name}", fontsize=10, color=INK)
        fig.text(0.704, pos - 0.028, f"{excursion[i]:+.4f} p.u. at {t[peak[i]]:.1f} min",
                 fontsize=9, color=MUTED)
    FOLDER.mkdir(parents=True, exist_ok=True)
    fig.savefig(FOLDER / "ACTIVSg2000.voltage.png", dpi=180)
    plt.close(fig)
    print(f"Voltage range {vm.min():.6f} to {vm.max():.6f} p.u.")


if __name__ == "__main__":
    plot()
