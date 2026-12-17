"""Run and plot the transformer energization and a comparison below the knee."""

import json
from pathlib import Path
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = ROOT / "build" / HERE.relative_to(ROOT)
APP = ROOT / "build/application/EMT/TransientSimulation"
NAME = "TransformerEnergization"
INK, MUTED, GRID = "#142D46", "#486078", "#DCE5EC"
BLUE, ORANGE, TEAL = "#125BC0", "#CD4D18", "#008573"
ABC = (BLUE, ORANGE, TEAL)
plt.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": MUTED,
    "axes.titlelocation": "left", "axes.titlesize": 12, "axes.titleweight": "bold", "axes.titlepad": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRID,
    "axes.grid": True, "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.65,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "lines.linewidth": 1.7, "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 155,
})


def simulate(name, close, current):
    subprocess.run([APP, f"{name}.solver.json"], cwd=WORK, check=True)
    with (WORK / f"{name}.csv").open() as stream:
        keys = stream.readline().strip().split(",")
        data = np.loadtxt(stream, delimiter=",")
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite monitor values in {name}")

    def phases(key):
        return data[:, [keys.index(f"{key}[{i}]") for i in (1, 2, 3)]]

    values = {
        "t": 1e3 * (data[:, 0] - close),
        "psi": phases("Transformer_T1_psi1"),
        "psi2": phases("Transformer_T1_psi2"),
        "im1": current * phases("Transformer_T1_im1"),
        "im2": current * phases("Transformer_T1_im2"),
        "iw": current * phases("Transformer_T1_iw1"),
        **{f"v{k}": phases(f"Bus_{k}_v") / 1e3 for k in range(2, 6)},
    }
    values["im"] = values["im1"] + values["im2"]
    return values


def circuit(fig):
    ax = fig.add_axes([0.045, 0.79, 0.91, 0.107], xlim=(0, 100), ylim=(-5, 5), aspect="equal")
    ax.axis("off")
    for x, y in [(7.4, 14), (18, 50.5), (56.5, 93)]:
        ax.plot([x, y], [0, 0], color=INK, lw=1.9)
    for x in [5.5, 52.4, 54.6]:
        ax.add_patch(Circle((x, 0), 1.9, fill=False, ec=INK, lw=1.7))
    u = np.linspace(-1, 1, 50)
    ax.plot(5.5 + 1.25*u, 0.65*np.sin(np.pi*u), color=INK, lw=1.3)
    ax.plot([14, 18], [0, 0], "o-", color=TEAL, lw=2.7, ms=5)
    ax.plot([93, 96, 93, 93], [1.4, 0, -1.4, 1.4], color=INK, lw=1.7)
    for x in (21, 46, 61, 89):
        ax.plot([x, x], [-1.45, 1.45], color=INK, lw=2.5)
    for x, label, value in [(5.5, "Source", "60 Hz"), (16, "S1", "Closed"),
                            (33.5, "L1    ·    150 km", "345 kV    /    twin Drake"),
                            (53.5, "T1", "250 MVA"), (75, "L2    ·    80 km", "138 kV    /    Hawk"),
                            (94, "Load", "20 MW")]:
        ax.text(x, 2.75, label, ha="center", va="bottom", weight="bold", color=INK)
        ax.text(x, -2.6, value, ha="center", va="top", color=MUTED)


def page(title, compare=False, stacked=False):
    fig, axes = plt.subplots(3 if stacked else 2, 1 if stacked else 2,
                             figsize=(12, 10 if stacked else 8.6))
    fig.subplots_adjust(left=0.083, right=0.966, bottom=0.106, top=0.716,
                        wspace=0.24, hspace=0.42 if stacked else 0.50)
    fig.text(0.045, 0.952, "GRIDKIT    /    EMT    /    TRANSFORMER ENERGIZATION",
             color=TEAL, weight="bold", size=9)
    fig.text(0.045, 0.910, title, weight="bold", size=21)
    circuit(fig)
    if compare:
        handles = [Line2D([], [], lw=2.5, color=BLUE, label="Saturable core"),
                   Line2D([], [], lw=2, color=ORANGE, ls="--", label="Linear comparison")]
    else:
        handles = [Line2D([], [], lw=2.5, color=c, label=f"Phase {p}") for p, c in zip("ABC", ABC)]
    fig.legend(handles=handles, ncol=len(handles), loc="center left", bbox_to_anchor=(0.036, 0.762))
    fig.text(0.958, 0.762, "Time from three-pole closure at phase A rising zero", ha="right",
             va="center", color=MUTED)
    return fig, axes.ravel()


def save(fig, pdf, name, note):
    fig.text(0.045, 0.022, note, size=10, color=MUTED)
    fig.savefig(HERE / "figures" / f"{name}.png")
    pdf.savefig(fig)
    plt.close(fig)


def mark(ax, t, y, label, color, offset):
    ax.plot(t, y, "o", ms=6, color=color, mec="white", zorder=5)
    ax.annotate(label, (t, y), xytext=offset, textcoords="offset points", va="center",
                color=color, weight="bold", bbox=dict(fc="white", ec="none", alpha=0.9, pad=2),
                arrowprops=dict(arrowstyle="-", color=color, lw=1))


def overview(pdf, x, knee):
    fig, axes = page("Inrush as the transformer enters saturation", stacked=True)
    t = x["t"]
    for ax, key, title, units in zip(axes, ("v5", "psi", "iw"),
            ("Load voltage to ground", "Primary flux linkage", "Current into the 345 kV winding"),
            ("kV", "p.u.", "A")):
        for phase, color in zip(x[key].T, ABC):
            ax.plot(t, phase, color=color)
        ax.set(title=title, ylabel=units, xlim=(0, 20), xticks=np.arange(0, 21, 2))
    axes[0].set_ylim(-330, 285)
    axes[1].set_ylim(-1.85, 2.02)
    axes[2].set(ylim=(-825, 1350), xlabel="Time after closing (ms)")
    for limit in (knee, -knee):
        axes[1].axhline(limit, color=MUTED, ls="--", lw=1.1)
        axes[1].text(19.85, limit, f"{limit:+.2f} knee", color=MUTED, va="center", ha="right",
                     bbox=dict(fc="white", ec="none", pad=1))
    for ax, key, phase, unit, offset in [(axes[0], "v5", 1, "kV", (41, 3)),
                                         (axes[1], "psi", 0, "p.u.", (40, 1)),
                                         (axes[2], "iw", 0, "A", (40, 0))]:
        y = x[key][:, phase]
        j = abs(y).argmax()
        mark(ax, t[j], y[j], f"{y[j]:,.4g} {unit}", ABC[phase], offset)
    save(fig, pdf, NAME, "The voltage surge peaks before saturation. Each phase draws an inrush pulse when the magnitude of its flux linkage exceeds 1.15 p.u.")


def waves(pdf, x, lines):
    fig, axes = page("The first surge through both lines")
    hv, lv = [1e3 * line["H"]["modes"][0]["tau"] for line in lines]
    for ax, key, title, arrival in zip(axes, ("v2", "v3", "v4", "v5"),
            ("L1 sending end", "Transformer primary", "Transformer secondary", "L2 receiving end"),
            (0, hv, hv, hv + lv)):
        for phase, color in zip(x[key].T, ABC):
            ax.plot(x["t"], phase, color=color, lw=1.5)
        ax.set(xlim=(0, 3.2), title=title, ylabel="Phase voltage (kV)", xticks=np.arange(0, 3.21, 0.4))
        if arrival:
            ax.axvline(arrival, color=MUTED, ls="--", lw=1)
            ax.text(arrival-0.04, 0.95, f"{arrival:.3f} ms", ha="right", va="top",
                    transform=ax.get_xaxis_transform(), rotation=90, color=MUTED, size=9)
    for ax in axes[2:]:
        ax.set_xlabel("Time after closing (ms)")
    save(fig, pdf, "TravellingWaves", "Dashed lines mark cumulative aerial-mode travel times. Transformer leakage limits how rapidly the secondary voltage rises.")


def core(pdf, x, knee):
    fig, axes = page("Both magnetizing branches cross the knee")
    for ax, psi, im, side in [(axes[0], "psi", "im1", "Primary"), (axes[1], "psi2", "im2", "Secondary")]:
        for limit in (-knee, knee):
            ax.axvline(limit, color=MUTED, ls="--", lw=1.1)
        for phase, color in enumerate(ABC):
            ax.plot(x[psi][:, phase], x[im][:, phase], color=color)
            peak = abs(x[psi][:, phase]).argmax()
            ax.plot(x[psi][peak, phase], x[im][peak, phase], "o", color=color, ms=6, mec="white", zorder=4)
        ax.set(title=f"{side} magnetizing branch", xlabel="Flux linkage (p.u.)",
               ylabel="Referred current (A)", xlim=(-1.75, 1.75), ylim=(-400, 700))
    for ax, key, title, units in [(axes[2], "psi", "Primary flux linkage", "p.u."),
                                  (axes[3], "iw", "Primary winding current", "A")]:
        for phase, color in zip(x[key].T, ABC):
            ax.plot(x["t"], phase, color=color, lw=1.4)
        ax.set(title=title, ylabel=units, xlim=(0, 100), xlabel="Time after closing (ms)")
    for limit in (-knee, knee):
        axes[2].axhline(limit, color=MUTED, ls="--", lw=1.1)
    save(fig, pdf, "Core", "Dots mark each phase’s largest flux magnitude. Both branch currents include core loss and are referred to the 345 kV winding.")


def comparison(pdf, x, linear, knee):
    fig, axes = page("How saturation changes phase A", compare=True)
    for ax, key, title, units, end in zip(axes, ("psi", "iw", "v5", "im"),
            ("Primary flux linkage", "Primary winding current", "Remote 138 kV bus", "Excitation current referred to the primary"),
            ("p.u.", "A", "Phase voltage (kV)", "A"), (20, 20, 20, 100)):
        ax.plot(x["t"], x[key][:, 0], color=BLUE)
        ax.plot(linear["t"], linear[key][:, 0], color=ORANGE, ls="--", lw=1.5)
        ax.set(title=title, ylabel=units, xlim=(0, end), xlabel="Time after closing (ms)",
               xticks=np.linspace(0, end, 6))
        ax.margins(y=0.12)
    axes[0].axhline(knee, color=MUTED, ls=":", lw=1)
    axes[0].text(19.65, knee+0.05, f"Knee  {knee:.2f}", ha="right", color=MUTED)
    for d, color, offset in [(x, BLUE, (28, -4)), (linear, ORANGE, (15, 22))]:
        y = d["iw"][:, 0]
        j = abs(y).argmax()
        mark(axes[1], d["t"][j], y[j], f"{y[j]:,.0f} A", color, offset)
    save(fig, pdf, "Saturation", "The comparison moves the knee above the entire flux swing. Excitation current includes both magnetizing branches and core loss.")


def main():
    solver = json.loads((WORK / f"{NAME}.solver.json").read_text())
    case = json.loads((WORK / solver["system_model_file"]).read_text())
    devices = {d["id"]: d["params"] for d in case["devices"]}
    tr = devices["T1"]
    knee = tr["knee"]
    close = solver["events"][0]["time"]
    current = np.sqrt(2/3) * case["params"]["va_base"] / tr["V1"]
    x = simulate(NAME, close, current)

    # Keep the unsaturated slope and core losses in the comparison run.
    tr["knee"] = 10.0
    solver.update(system_model_file="Linear.case.json", output_file="Linear.csv")
    (WORK / "Linear.case.json").write_text(json.dumps(case))
    (WORK / "Linear.solver.json").write_text(json.dumps(solver))
    linear = simulate("Linear", close, current)
    for key in ("psi", "psi2"):
        assert np.all(np.max(abs(x[key]), axis=0) > knee)
        assert np.max(abs(linear[key])) < tr["knee"]
    with PdfPages(HERE / f"{NAME}.pdf", metadata={"CreationDate": None}) as pdf:
        overview(pdf, x, knee)
        waves(pdf, x, [devices["L1"], devices["L2"]])
        core(pdf, x, knee)
        comparison(pdf, x, linear, knee)


if __name__ == "__main__":
    main()
