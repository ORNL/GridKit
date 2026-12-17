#!/usr/bin/env python3
"""Compare GridKit line monitors with PSCAD at matching times."""

import argparse
import csv
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent / "LineDistributed"
ROOT = HERE.parents[3]
WORK = ROOT / "build" / HERE.relative_to(ROOT)
PREVIEWS = {
    "Bergeron": "StepOpen", "Lumped": "Pi80", "Pulse": "PulseCable",
    "Propagation": "Aerial25R100", "Coupling": "PhasePulse", "Surge": "FastAerial",
    "Junction": "OverheadCable", "Energization": "Close090", "Fault": "FaultABC",
}
BLUE, ORANGE, TEAL = "#125BC0", "#CD4D18", "#008573"
INK, MUTED = "#142D46", "#486078"


def read(path):
    with path.open() as stream:
        keys = stream.readline().strip().split(",")
        values = np.loadtxt(stream, delimiter=",").T
    if not np.isfinite(values).all() or np.any(np.diff(values[0]) < 0):
        raise ValueError(f"Invalid waveform in {path}")
    return dict(zip(keys, values, strict=True))


def reference(path, full):
    if full:
        with np.load(WORK / "pscad" / path.stem / "waveforms.npz") as data:
            valid = data["valid"]
            return {k: data[k][valid] for k in data if k != "valid"}
    v = read(path.with_suffix(".v.ref.csv"))
    i = read(path.with_suffix(".i.ref.csv"))
    np.testing.assert_array_equal(v["t"], i["t"])
    return v | i


def monitor(study, name, t):
    x = read(WORK / study / f"{name}.csv")
    idx = np.searchsorted(x["t"], t - 1e-12)
    np.testing.assert_allclose(x["t"][idx], t, atol=1e-10, rtol=0)
    x = {k: v[idx] for k, v in x.items()}
    if study == "Lumped" and name != "Pi0":
        # The terminal currents include the end shunts of the ladder.
        solver = json.loads((HERE / study / f"{name}.solver.json").read_text())
        on, off = solver["events"]
        drive = (t + 1e-12 >= on["time"]) & (t + 1e-12 < off["time"])
        case = ROOT / "cases/EMT/LineDistributed" / study / solver["system_model_file"]
        loads = {d["id"]: d["params"]["Z"]["D"][0][0] for d in json.loads(case.read_text())["devices"]
                 if d["class"] == "LoadZ"}
        x["I1"] = drive * on["devices"]["src"]["u"][0] - x["Bus_1_v"] / loads["Rs"]
        x["I2"] = x["Bus_2_v"] / loads["R"]
    else:
        # Both PSCAD meters point from the sending end to the receiving end.
        last = "L2" if study == "Junction" else "L"
        for phase in ("[1]", "[2]", "[3]") if "Bus_1_v[1]" in x else ("",):
            x["I1" + phase] = x["LineDistributed_L_i_c1" + phase] - x["LineDistributed_L_i_inc1" + phase]
            x["I2" + phase] = x[f"LineDistributed_{last}_i_inc2{phase}"] - x[f"LineDistributed_{last}_i_c2{phase}"]
        if study == "Junction":
            x["I3"] = x["LineDistributed_L_i_inc2"] - x["LineDistributed_L_i_c2"]
    return x


def error(actual, expected, prefixes):
    names = [k for k in expected if k.startswith(prefixes)]
    ref = np.array([expected[k] for k in names])
    diff = np.array([actual[k] for k in names]) - ref
    i, j = np.unravel_index(abs(diff).argmax(), diff.shape)
    maximum = 100 * abs(diff).max(axis=0) / abs(ref).max()
    relative = 100 * np.linalg.norm(diff) / np.linalg.norm(ref)
    return maximum, (maximum[j], relative, names[i], expected["t"][j])


def comparison(project, full):
    name, study = project.stem, project.parents[1].name
    ref = reference(project, full)
    x = monitor(study, name, ref["t"])
    v, voltage = error(x, ref, "Bus_")
    i, current = error(x, ref, ("I1", "I2", "I3", "Switch_"))
    step = ET.parse(project).find("./paramlist/param[@name='time_step']").get("value")
    row = (study, name, step, len(v), *voltage, *current)
    return row, x, ref, v, i


def plot(pdf, out, row, x, ref, v, i):
    study, name, step, count, vmax, vl2, _, _, imax, il2, _, _ = row
    ac = study in ("Fault", "Energization")
    t = ref["t"] * (1e3 if ac else 1e6)
    scale = 1e-3 if ac else 1
    phases = ("[1]", "[2]", "[3]") if "Bus_1_v[1]" in ref else ("",)
    panels = [("Bus_1_v", "Sending voltage"), ("Bus_2_v", "Receiving voltage"),
              ("I1", "Sending current"), ("I2", "Receiving current")]
    if study == "Junction":
        panels.extend([("Bus_3_v", "Junction voltage"), ("I3", "Junction current")])
    if study == "Fault":
        panels.extend([("Switch_S_i12", "Fault current"), ("Switch_S_i12", "Clearing at current zero (ms)")])
    nrows = len(panels) // 2 + 1
    fig, axes = plt.subplots(nrows, 2, figsize=(12, 2.2*nrows + 2))
    fig.subplots_adjust(left=0.082, right=0.967, bottom=0.11, top=0.78, hspace=0.43, wspace=0.23)
    fig.text(0.044, 0.95, "GRIDKIT    /    EMT    /    PSCAD 5.1", color=TEAL, weight="bold", size=10)
    fig.text(0.963, 0.95, f"{pdf.get_pagecount()+1:02d}", ha="right", color=TEAL, weight="bold", size=12)
    fig.text(0.044, 0.894, f"{study}    /    {name}", size=21, weight="bold")
    fig.text(0.963, 0.90, f"PSCAD step   {float(step)*1000:g} ns     •     {count:,} samples",
             color=MUTED, ha="right", size=11)
    colors = (BLUE, ORANGE, TEAL)
    handles = [Line2D([], [], color=INK, label="GridKit"),
               Line2D([], [], color=INK, marker="o", mfc="white", ls="", label="PSCAD")]
    if len(phases) == 3:
        handles += [Line2D([], [], color=c, lw=3, label=p) for c, p in zip(colors, "ABC")]
    fig.legend(handles=handles, ncol=len(handles), loc="center left", frameon=False,
               bbox_to_anchor=(0.036, 0.852))
    for ax, (key, title) in zip(axes.flat, panels):
        unit = "V" if key.startswith("Bus") else "A"
        ax.set(title=title, ylabel=("k" if ac else "") + unit)
        zoom = study == "Fault" and ax == axes[2, 1]
        ax.set_xlim((15, 22) if zoom else (0, t[-1]))
        ax.tick_params(labelbottom=zoom)
        dots = np.arange(0, count, max(1, count // (300 if zoom else 60)))
        for phase, color in zip(phases, colors):
            k = key + phase
            ax.plot(t, scale * x[k], c=color, lw=1.5)
            ax.plot(t[dots], scale * ref[k][dots], "o", mec=color, mfc="white", ms=3.5)
        if max(map(abs, ax.get_ylim())) < 1e-8:
            ax.set_ylim(-0.01, 0.01)
    for ax, values, title, color in zip(axes[-1], (v, i), ("Voltage", "Current"), (BLUE, TEAL)):
        ax.plot(t, values, c=color, lw=1.1)
        ax.set(title=f"{title} difference   /   maximum across channels",
               ylabel="% of peak", xlabel="Time (ms)" if ac else "Time (µs)")
        ax.set(xlim=(0, t[-1]), ylim=(0, max(0.001, 1.12 * max(values))))
    for ax in axes.flat:
        ax.grid(color="#DCE5EC", lw=0.7)
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#DCE5EC")
        ax.tick_params(colors=MUTED, length=0)
    fig.text(0.044, 0.025, f"Voltage    max {vmax:.3g}%    relative L2 {vl2:.3g}%"
             f"           Current    max {imax:.3g}%    relative L2 {il2:.3g}%", color=MUTED, size=11)
    if name == PREVIEWS[study]:
        folder = out / study / "figures"
        folder.mkdir(exist_ok=True, parents=True)
        fig.savefig(folder / f"{study}.comparison.png", dpi=150)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Use full recordings and refresh published comparisons")
    args = parser.parse_args()
    out = HERE if args.full else WORK
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": MUTED,
                         "axes.titlelocation": "left", "axes.titleweight": "bold",
                         "axes.titlesize": 11, "axes.axisbelow": True, "pdf.fonttype": 42})
    with PdfPages(out / "LineDistributed.comparison.pdf", metadata={"CreationDate": None}) as pdf, \
            (out / "errors.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["study", "case", "pscad_step_us", "samples",
                         "v_max_pct", "v_l2_pct", "v_channel", "v_time_s",
                         "i_max_pct", "i_l2_pct", "i_channel", "i_time_s"])
        for study in PREVIEWS:
            for solver in sorted((HERE / study).glob("*.solver.json")):
                name = solver.name.removesuffix(".solver.json")
                path = solver.parent / "reference" / f"{name}.pscx"
                row, *data = comparison(path, args.full)
                writer.writerow([f"{v:.8g}" if isinstance(v, float) else v for v in row])
                plot(pdf, out, row, *data)


if __name__ == "__main__":
    main()
