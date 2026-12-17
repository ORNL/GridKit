#!/usr/bin/env python3
"""Plot GridKit EMT line responses. Use --run to regenerate the monitors."""

import argparse
import subprocess
import sys
from pathlib import Path
from functools import lru_cache

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = ROOT / "build" / HERE.relative_to(ROOT)
sys.path.insert(0, str(ROOT / "cases/EMT/LineDistributed"))
from parameters import F, S, Line
from generate import ANGLES, CLOSE, FAST, FAULT, OPEN, PEAK, SOURCE, STEP, TAU, closing

INK, MUTED, GRID = "#142D46", "#486078", "#DCE5EC"
BLUE, ORANGE, TEAL, PURPLE, GRAY = "#125BC0", "#CD4D18", "#008573", "#8946A0", "#617588"
ABC = [BLUE, ORANGE, TEAL]
LINES = [(138, "138 kV  ·  Hawk", BLUE), (345, "345 kV  ·  twin Drake", ORANGE),
         (765, "765 kV  ·  quad Drake", TEAL), ("cable", "Screened cable", PURPLE)]
SURGES = [("aerial", "Aerial", BLUE), ("earth", "Earth return", ORANGE), ("cable", "Cable", PURPLE)]
plt.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": MUTED,
    "axes.titlelocation": "left", "axes.titlesize": 12, "axes.titleweight": "bold", "axes.titlepad": 10,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRID,
    "axes.grid": True, "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.65,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "xtick.minor.visible": False, "ytick.minor.visible": False, "lines.linewidth": 1.85,
    "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 155,
})


@lru_cache(maxsize=12)
def read(name):
    with (WORK / f"{name}.csv").open() as f:
        labels = f.readline().strip().split(",")
        x = np.loadtxt(f, delimiter=",").T
    assert np.isfinite(x).all() and np.all(np.diff(x[0]) >= 0), name
    return dict(zip(labels, x))


def page(title, subtitle, labels, colors, rows=2, cols=2):
    fig, axes = plt.subplots(rows, cols, figsize=(12, 8.25), squeeze=False)
    fig.subplots_adjust(left=0.082, right=0.974, top=0.737, bottom=0.11, wspace=0.235,
                        hspace=0.49 if rows == 2 else 0.72)
    fig.text(0.045, 0.943, "GRIDKIT    /    EMT    /    TRANSMISSION LINES", fontsize=9,
             color=TEAL, weight="bold")
    fig.text(0.045, 0.886, title, fontsize=22, weight="bold")
    fig.text(0.045, 0.844, subtitle, fontsize=11, color=MUTED)
    handles = [Line2D([], [], color=c, lw=3) for c in colors]
    fig.legend(handles, labels, ncol=len(labels), loc="center left", bbox_to_anchor=(0.037, 0.811),
               handlelength=2, columnspacing=2.2)
    return axes.ravel()


def panel(ax, title, units, limits, xlabel="Time after launch (µs)", ylim=None):
    ax.set(title=title, ylabel=units, xlabel=xlabel, xlim=limits, ylim=ylim)
    ax.margins(y=0.09)
    if ylim is None:
        ax.autoscale(enable=True, axis="y")


def save(pdf, name, note):
    fig = plt.gcf()
    fig.text(0.952, 0.943, f"{pdf.get_pagecount() + 1:02}", ha="right", color=TEAL,
             fontsize=12, weight="bold")
    fig.text(0.045, 0.025, note, fontsize=10, color=MUTED)
    group, filename = name.split("/")
    fig.savefig(HERE / group / "figures" / f"{filename}.png")
    pdf.savefig(fig)
    plt.close(fig)


def marker(ax, t, color=GRAY):
    ax.axvline(t, color=color, lw=1.1, linestyle=(0, (4, 3)), zorder=1)


def pulse(pdf):
    a, b, c, d = page("A pulse on four line designs",
        "80 km   /   1 kV rectangular source, 120 µs wide   /   Both ends terminated in each line’s high-frequency impedance",
        [label for _, label, _ in LINES], [color for _, _, color in LINES])
    for kv, _, color in LINES:
        x = read(f"Pulse/Pulse{str(kv).title()}")
        t = (x["t"] - STEP) * 1e6
        v = x["Bus_2_v"]
        a.plot(t, v, color=color)
        b.plot(t, x["LineDistributed_L_i_inc2"] - x["LineDistributed_L_i_c2"], color=color)
        if kv != "cable":
            c.plot(t, v, color=color)
            d.plot(t, v, color=color)
    panel(a, "Receiving voltage", "V", (230, 660))
    panel(b, "Current into the load", "A", (230, 660))
    panel(c, "Overhead lines  /  leading edge", "V", (266, 280), ylim=(-20, 520))
    panel(d, "Overhead lines  /  near the crest", "V", (290, 387), ylim=(469, 499))
    save(pdf, "Pulse/pulse", "The overhead traces show the aerial mode. The cable pulse arrives later and drives more current into its lower resistance.")


def frequency(pdf):
    lines = LINES + [(345, "345 kV  ·  earth return", GRAY)]
    axes = page("Frequency response of the line parameters",
        "80 km   /   Per-mode values before rational fitting   /   The three overhead designs use the aerial mode unless marked",
        [label for _, label, _ in lines], [color for _, _, color in lines])
    for kv, label, color in lines:
        fd = Line(kv, 80)
        i = int("earth" in label)
        values = [1e3 * fd.Z[i].real, 1 / abs(fd.Yc[i]), -20 * np.log10(abs(fd.H[i])),
                  -1e6 * np.unwrap(np.angle(fd.H[i])) / S.imag]
        for ax, v in zip(axes, values):
            ax.loglog(F, v, color=color)
    for ax, title, unit in zip(axes, ["Series resistance", "Characteristic impedance magnitude",
                                      "One-way attenuation", "Phase delay beyond the flight time"],
                               ["Ω / km", "Ω", "dB", "µs"]):
        panel(ax, title, unit, (1, 1e6), "Frequency (Hz)")
        ax.tick_params(which="minor", length=0)
        ax.set_xticks(10.**np.arange(7), ["1", "10", "100", "1k", "10k", "100k", "1M"])
        valid = np.concatenate([y.get_ydata()[(F >= 1) & (F <= 1e6)] for y in ax.lines])
        ax.set_ylim(valid.min() * 0.8, valid.max() * 1.25)
    save(pdf, "Pulse/frequency", "Phase delay uses the unwrapped phase after removing the constant flight time. Both axes use logarithmic scales.")


def distance(pdf):
    a, b, c, d = page("How the pulse spreads with distance",
        "345 kV geometry   /   1 kV, 120 µs pulse   /   300 Ω source and load   /   100 Ω·m soil",
        ["25 km", "80 km", "200 km"], ABC)
    for km, color in zip([25, 80, 200], ABC):
        for i, (full, aligned) in enumerate([(a, c), (b, d)]):
            x = read(f"Propagation/{['Aerial', 'Earth'][i]}{km}R100")
            t = (x["t"] - STEP) * 1e6
            full.plot(t, x["Bus_2_v"], color=color)
            aligned.plot(t - 1e6 * Line(345, km).tau[i], x["Bus_2_v"], color=color)
    for ax, title in [(a, "Aerial mode"), (b, "Earth-return mode")]:
        panel(ax, title, "V", (0, 1100), ylim=(-25, 530))
    panel(c, "Aerial mode  /  leading edge", "V", (-1, 20), "Time after flight delay (µs)")
    panel(d, "Earth return  /  full pulse", "V", (-10, 350), "Time after flight delay (µs)")
    save(pdf, "Propagation/distance", "The lower panels subtract each mode’s flight time. The remaining spread comes from frequency-dependent propagation and termination.")


def soil(pdf):
    a, b, c, d = page("How soil resistivity changes the pulse edges",
        "345 kV geometry   /   80 km   /   1 kV, 120 µs pulse   /   300 Ω source and load",
        ["10 Ω·m", "100 Ω·m", "1,000 Ω·m"], ABC)
    for rho, color in zip([10, 100, 1000], ABC):
        for i, axes in enumerate([(a, c), (b, d)]):
            x = read(f"Propagation/{['Aerial', 'Earth'][i]}80R{rho}")
            t = (x["t"] - STEP) * 1e6
            for ax in axes:
                ax.plot(t, x["Bus_2_v"], color=color)
    panel(a, "Aerial mode  /  first arrival", "V", (267, 275))
    panel(b, "Earth return  /  first arrival", "V", (260, 360))
    panel(c, "Aerial mode  /  trailing edge", "V", (387, 395))
    panel(d, "Earth return  /  trailing edge", "V", (380, 480))
    save(pdf, "Propagation/soil", "All four panels show receiving voltage. The aerial edge changes over microseconds, while the earth-return pulse shifts by tens of microseconds.")


def surges(pdf):
    a, b, c, d = page("Fast and slow surges",
        "80 km   /   1 kV double-exponential source   /   345 kV overhead modes and screened cable   /   Resistive terminations",
        [label for _, label, _ in SURGES], [color for _, _, color in SURGES])
    for label, _, color in SURGES:
        for prefix, front, tail, scale in [("fast", a, c, 1e6), ("slow", b, d, 1e3)]:
            x = read(f"Surge/{prefix.title()}{label.title()}")
            for ax in (front, tail):
                ax.plot((x["t"] - STEP) * scale, x["Bus_2_v"], color=color)
    panel(a, "Fast surge  /  receiving voltage", "V", (240, 650))
    panel(b, "Slow surge  /  receiving voltage", "V", (0, 6.8), "Time after launch (ms)")
    panel(c, "Fast surge  /  first 100 µs overhead", "V", (265, 365))
    panel(d, "Slow surge  /  first millisecond", "V", (0.2, 1), "Time after launch (ms)")
    save(pdf, "Surge/surges", "The source crests at 2.09 µs in the fast case and 250 µs in the slow case. Source and load resistances equal each mode’s high-frequency impedance.")


def coupling(pdf):
    a, b, c, d = page("Voltage induced on the undriven phases",
        "Transposed 345 kV line   /   80 km   /   1 kV, 120 µs on A only   /   All phases terminated in 300 Ω at both ends",
        ["Phase A", "Phases B and C", "Aerial response", "Earth-return response"], [BLUE, ORANGE, TEAL, PURPLE])
    x = read("Coupling/PhasePulse")
    t = (x["t"] - STEP) * 1e6
    for i, color in [(1, BLUE), (2, ORANGE)]:
        a.plot(t, x[f"Bus_1_v[{i}]"], color=color)
        b.plot(t, x[f"Bus_2_v[{i}]"], color=color)
    for i, color in enumerate([TEAL, PURPLE]):
        mode = read(f"Propagation/{['Aerial', 'Earth'][i]}80R100")
        c.plot((mode["t"] - STEP) * 1e6, mode["Bus_2_v"], color=color)
    d.plot(t, x["Bus_2_v[2]"], color=ORANGE)
    d.axhline(0, color=GRAY, lw=0.8)
    panel(a, "Sending voltage", "V", (-20, 750), ylim=(-180, 590))
    panel(b, "Receiving voltage", "V", (-20, 750), ylim=(-180, 590))
    panel(c, "Separate modal runs  /  receiving voltage", "V", (230, 620))
    panel(d, "Induced voltage at the far end", "V", (230, 620))
    save(pdf, "Coupling/coupling", "B and C coincide by symmetry. Each induced voltage is one third of the earth-return response minus one third of the aerial response.")


def reflections(pdf):
    a, b, c, d = page("Reflections at four terminations",
        "Lossless 90 km line   /   300 Ω surge impedance   /   1 kV step through 100 Ω   /   One-way flight time 0.30 ms",
        ["Open", "900 Ω", "300 Ω  ·  matched", "75 Ω"], [BLUE, PURPLE, TEAL, ORANGE])
    for load, color in zip(["open", "900", "300", "75"], [BLUE, PURPLE, TEAL, ORANGE]):
        x = read(f"Bergeron/Step{load.title()}")
        t = (x["t"] - STEP) * 1e3
        a.plot(t, x["Bus_1_v"], color=color)
        b.plot(t, x["Bus_2_v"], color=color)
        c.plot(t, x["LineDistributed_L_i_c1"] - x["LineDistributed_L_i_inc1"], color=color)
        d.plot(t, x["LineDistributed_L_i_inc2"] - x["LineDistributed_L_i_c2"], color=color)
    for ax, label, units in [(a, "Sending voltage", "V"), (b, "Receiving voltage", "V"),
                             (c, "Current entering the line", "A"), (d, "Current into the load", "A")]:
        panel(ax, label, units, (-0.1, 3.1), "Time after step (ms)", (-110, 1620) if units == "V" else (-1.7, 6.2))
        ax.set_xticks(np.arange(0, 3.1, 0.6))
    save(pdf, "Bergeron/reflections", "The 750 V incident step doubles at the open end. Each successive reflection returns to the same terminal 0.60 ms later.")


def junction(pdf):
    a, b, c, d = page("Crossing an overhead-to-cable junction",
        "80 km of each line   /   1 kV, 120 µs pulse   /   345 kV aerial mode and screened cable   /   Resistive outer terminations",
        ["Sending end", "Junction", "Receiving end"], ABC)
    for name, ax, current in [("Junction/OverheadCable", a, c), ("Junction/CableOverhead", b, d)]:
        x = read(name)
        t = (x["t"] - STEP) * 1e6
        for bus, color in zip([1, 3, 2], ABC):
            ax.plot(t, x[f"Bus_{bus}_v"], color=color)
        current.plot(t, x["LineDistributed_L_i_c1"] - x["LineDistributed_L_i_inc1"], color=BLUE)
        current.plot(t, x["LineDistributed_L_i_inc2"] - x["LineDistributed_L_i_c2"], color=ORANGE)
        current.plot(t, x["LineDistributed_L2_i_inc2"] - x["LineDistributed_L2_i_c2"], color=TEAL)
    for ax, direction in [(a, "Overhead to cable"), (b, "Cable to overhead")]:
        panel(ax, direction, "V", (-40, 1130), ylim=(-440, 870))
    panel(c, "Current toward the load", "A", (-40, 1130))
    panel(d, "Current toward the load", "A", (-40, 1130))
    save(pdf, "Junction/junction", "The lower cable impedance reverses the reflected voltage when the pulse enters the cable. Reversing the route gives a positive reflection.")


def lumped(pdf):
    axes = page("A distributed delay and cascaded π sections",
        "Lossless 90 km line   /   300 Ω source and load   /   1 kV, 120 µs pulse   /   Equal total inductance and capacitance",
        ["LineDistributed", "LineLumped"], [GRAY, BLUE])
    for ax, sections in zip(axes, (1, 5, 20, 80)):
        for n, color in [(0, GRAY), (sections, BLUE)]:
            x = read(f"Lumped/Pi{n}")
            ax.plot((x["t"] - STEP) * 1e6, x["Bus_2_v"], color=color)
        panel(ax, f"{sections} π section" + ("s" if sections > 1 else ""), "V", (0, 900), ylim=(-200, 700))
    save(pdf, "Lumped/lumped", "The distributed line delivers a delayed rectangle. Refining the π ladder narrows the transition while high-frequency ringing remains near the edges.")


def phases(ax, x, channel, offset=0, scale=1e-3):
    for i, color in enumerate(ABC, 1):
        ax.plot((x["t"] - offset) * 1e3, x[f"{channel}[{i}]"] * scale, color=color, linewidth=1.45)


def energize(pdf):
    a, b, c, d = page("Closing onto an open-ended line",
        "345 kV, 60 Hz   /   150 km   /   25 Ω source   /   Three poles close simultaneously on a de-energized line",
        ["Phase A", "Phase B", "Phase C"], ABC)
    for angle, voltage, current, label in [(0, a, c, "crest"), (-90, b, d, "rising zero")]:
        x = read(closing(angle))
        phases(voltage, x, "Bus_2_v", CLOSE)
        phases(current, x, "Switch_S_i12", CLOSE, 1)
        panel(voltage, f"Closing at the phase A {label}", "Receiving kV", (-0.6, 20),
              "Time after closing (ms)", (-565, 565))
        panel(current, "Sending current", "A", (-0.6, 20), "Time after closing (ms)", (-1010, 1010))
    save(pdf, "Energization/energization", "Closing at the phase A zero reduces the peak on A. Phase B still reaches about 508 kV in magnitude.")


def sweep(pdf):
    a, b = page("Peak voltage versus closing angle",
        "345 kV open-ended line   /   150 km   /   37 simultaneous three-pole closures   /   Maximum absolute receiving voltage over 21 ms",
        ["Phase A", "Phase B", "Phase C", "Highest of the three phases"], ABC + [INK], cols=1)
    peaks = np.array([[np.max(abs(read(closing(deg))[f"Bus_2_v[{i}]"])) for i in (1, 2, 3)]
                      for deg in ANGLES]) / PEAK
    for values, color in zip(peaks.T, ABC):
        a.plot(ANGLES, values, "o-", markersize=4, color=color)
    worst = peaks.max(axis=1)
    b.plot(ANGLES, worst, "o-", markersize=4, color=INK)
    for ax, title in [(a, "Individual phases"), (b, "Largest phase peak  /  expanded scale")]:
        panel(ax, title, "Peak (p.u.)", (-92, 92), "Phase A closing angle relative to its positive crest (degrees)")
        ax.set_xticks(np.arange(-90, 91, 15))
    save(pdf, "Energization/closing-angle", f"1 p.u. = {PEAK/1e3:.1f} kV phase-to-ground peak. Across the sampled angles the largest phase peak ranges from {worst.min():.3f} to {worst.max():.3f} p.u.")


def faults(pdf):
    axes = page("Receiving-end faults and recovery",
        "345 kV, 60 Hz   /   150 km   /   375 Ω load   /   8 Ω per faulted phase   /   Dashed lines mark fault inception and the opening command",
        ["Phase A", "Phase B", "Phase C"], ABC, rows=3)
    for j, name in enumerate(["Fault/FaultAG", "Fault/FaultABC"]):
        x = read(name)
        for i, (channel, title, unit, limit) in enumerate([
                ("Bus_1_v", ["A to ground", "Three phases to ground"][j], "Sending kV", 370),
                ("Bus_2_v", "Receiving voltage", "kV", 370),
                ("Switch_S_i12", "Fault current", "kA", 5.4)]):
            ax = axes[j + 2 * i]
            phases(ax, x, channel)
            marker(ax, FAULT * 1e3)
            marker(ax, OPEN * 1e3)
            panel(ax, title, unit, (0, 36), "Time (ms)" if i == 2 else "", (-limit, limit))
    save(pdf, "Fault/faults", "The fault is applied at 4 ms. After the 15 ms opening command, each faulted phase disconnects when its own current reaches zero.")


def clearing(pdf):
    a, b = page("Three poles clear at three different current zeros",
        "Three-phase-to-ground fault   /   150 km, 345 kV   /   The shaded interval starts at the opening command and ends at the last current zero",
        ["Phase A", "Phase B", "Phase C"], ABC, cols=1)
    x = read("Fault/FaultABC")
    zeros = []
    for i in range(1, 4):
        current = x[f"Switch_S_i12[{i}]"]
        index = np.flatnonzero(abs(current) > 1e-6)[-1] + 1
        zeros.append(x["t"][index] * 1e3)
    for ax, channel, title, unit in [(a, "Switch_S_i12", "Fault current", "kA"),
                                     (b, "Bus_2_v", "Receiving voltage", "kV")]:
        phases(ax, x, channel)
        panel(ax, title, unit, (13, 24), "Time (ms)", (-5.3, 5.3) if ax is a else (-365, 365))
        ax.axvspan(OPEN * 1e3, max(zeros), color="#EDF3F8", zorder=-1)
        for t, color in zip(zeros, ABC):
            marker(ax, t, color)
            ax.plot(t, 0, "o", color=color, ms=6)
    for t, color, phase in zip(zeros, ABC, "ABC"):
        a.text(t, 4.4, f"{phase}   {t:.3f} ms", ha="center", color=color, weight="bold",
               bbox={"facecolor": "white", "edgecolor": "none", "pad": 2})
    save(pdf, "Fault/clearing", "The last phase clears about 6.66 ms after the opening command. The 375 Ω load remains connected throughout.")


def reference(fd, i):
    # Invert the unfitted, terminated line response on a uniform frequency grid.
    dt, n = 0.125e-6, 2**19
    f = np.fft.rfftfreq(n, dt)
    s = 2j * np.pi * f
    y = np.interp(f, F, fd.Yc[i])
    h = np.interp(f, F, fd.H[i]) * np.exp(-s * fd.tau[i])
    z = fd.z[i]
    gamma = (z * y - 1) / (z * y + 1)
    g = (1 + gamma) * h / (1 + gamma * h**2 + z * y * (1 - gamma * h**2))
    # Use the lowest-frequency series resistance for the DC divider.
    g[0] = z / (2 * z + fd.length * fd.Z[i, 0].real)
    a, b = FAST
    tp = np.log(b / a) / (b - a)
    E = SOURCE * (1 / (s + a) - 1 / (s + b)) / (np.exp(-a * tp) - np.exp(-b * tp))
    return np.arange(7000) * dt, np.fft.irfft(E * g)[:7000] / dt


def validation(pdf):
    a, b = page("Fast-surge check against the unfitted line",
        "80 km   /   GridKit waveforms and an inverse Fourier calculation from the original frequency samples   /   1 kV source",
        ["Aerial", "Earth return", "Cable", "Fourier samples"], [BLUE, ORANGE, PURPLE, GRAY], cols=1)
    for label, _, color in SURGES:
        fd = Line("cable" if label == "cable" else 345, 80)
        t, v = reference(fd, int(label == "earth"))
        x = read(f"Surge/Fast{label.title()}")
        u = np.interp(t + STEP, x["t"], x["Bus_2_v"])
        a.plot(t * 1e6, u, color=color)
        a.plot(t[::96] * 1e6, v[::96], "o", ms=4, mec=GRAY, mfc="white")
        b.plot(t * 1e6, u - v, color=color, lw=1.3)
        print(f"Fast surge {label} maximum difference {max(abs(u - v)):.4f} V")
    panel(a, "Receiving voltage", "V", (240, 650))
    panel(b, "GridKit minus Fourier calculation", "V", (240, 650))
    save(pdf, "Surge/validation", "Circles show every 96th reference sample. Differences include interpolation, frequency truncation, rational fitting and time integration.")


def check():
    for load, gamma in [("open", 1), ("900", 0.5), ("300", 0), ("75", -0.6)]:
        x = read(f"Bergeron/Step{load.title()}")
        t = STEP + TAU * np.arange(2, 11, 2)
        v = 750 * (1 + gamma) * np.cumsum((-0.5 * gamma)**np.arange(5))
        np.testing.assert_allclose(np.interp(t, x["t"], x["Bus_2_v"]), v, atol=1e-7)
    x = read("Coupling/PhasePulse")
    air, earth = [np.interp(x["t"], m["t"], m["Bus_2_v"]) for m in
                  [read("Propagation/Aerial80R100"), read("Propagation/Earth80R100")]]
    for i, expected in enumerate(((2 * air + earth) / 3, (earth - air) / 3, (earth - air) / 3), 1):
        np.testing.assert_allclose(x[f"Bus_2_v[{i}]"], expected, atol=0.02)
    for name, step in [("Coupling/PhasePulse", 1e-7), ("Fault/FaultAG", 2e-6)]:
        base, fine = read(name), read(name + "Fine")
        t = np.arange(0, base["t"][-1], step)
        delta = [np.interp(t, base["t"], base[k]) - np.interp(t, fine["t"], fine[k])
                 for k in base if k.startswith("Bus_2_v")]
        print(f"{name} tolerance refinement, max voltage change {np.max(np.abs(delta)):.5g} V")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="Regenerate the GridKit monitor files")
    if parser.parse_args().run:
        for path in sorted(WORK.glob("*/*.solver.json")):
            subprocess.run([ROOT / "build/application/EMT/TransientSimulation", path.name],
                           cwd=path.parent, check=True)
    check()
    with PdfPages(HERE / "LineDistributed.pdf", metadata={"CreationDate": None}) as pdf:
        for plot in (pulse, frequency, distance, soil, surges, coupling, reflections, junction,
                     lumped, energize, sweep, faults, clearing, validation):
            plot(pdf)
