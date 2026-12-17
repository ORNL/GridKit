"""Extract the validation traces from Windows PSCAD recordings using GridParse."""

import argparse
import json
from pathlib import Path

import numpy as np
from gridparse.tools.pscad.run import recorded

from simulate import HERE, OUTPUT


def export(project, folder):
    name = project.stem
    study = project.parents[1].name
    solver = json.loads((project.parents[1] / f"{name}.solver.json").read_text())
    dt = solver["dt_monitor"]
    settle = 0.1 if study == "Fault" else 0
    data = recorded(folder / f"{name}.psout", settle)
    t = np.arange(1, round(solver["tmax"] / dt) + 1) * dt
    n = 3 if study in ("Coupling", "Energization", "Fault") else 1
    expected = {"V1", "V2", "I1", "I2"}
    if study == "Fault":
        expected.add("Isw")
    elif study != "Energization":
        expected.add("Iref")
    if study == "Junction":
        expected.update(("V3", "I3"))
    if set(data) != expected:
        raise ValueError(f"{name} unexpected channels {set(data) ^ expected}")

    voltage, current = {}, {}
    for group, trace in data.items():
        width = 1 if group == "Iref" else n
        np.testing.assert_allclose(trace.time, t, atol=1e-10, rtol=0)
        if trace.values.shape != (len(t), width) or not np.isfinite(trace.values).all():
            raise ValueError(f"{name} invalid recording for {group}")
        if group.startswith("V"):
            table, key = voltage, f"Bus_{group[1]}_v"
        else:
            table, key = current, "Switch_S_i12" if group == "Isw" else group
        for phase, samples in enumerate(trace.values.T, 1):
            table[f"{key}[{phase}]" if width > 1 else key] = 1000 * samples

    # Keep full resolution in the build tree. The portable references retain
    # regular samples, the extrema and the sharp fronts with their neighbours.
    keep = np.zeros(len(t), dtype=bool)
    stride = max(1, len(t) // 1000)
    keep[::stride] = True
    keep[-1] = True
    for key, samples in (voltage | current).items():
        for peak in (samples.argmax(), samples.argmin()):
            keep[max(0, peak-stride):peak+stride+1] = True
        if key.startswith("Switch_"):
            # At 1 GΩ the open fault draws less than 1 mA. Keep the clearing interval.
            conducting = np.flatnonzero(abs(samples) > 0.01)
            if len(conducting):
                end = conducting[-1]
                keep[end-2:end+4] = True
        scale = np.max(abs(samples))
        if scale > 1e-6:
            jumps = np.where(abs(np.diff(samples)) > 0.015 * scale)[0]
            for shift in range(-2, 4):
                keep[(jumps + shift).clip(0, len(t) - 1)] = True

    # PSCAD reports the right limit. TransientSimulation matches the first
    # (left) row at a discontinuity. Check both neighbouring samples instead.
    valid = np.ones(len(t), dtype=bool)
    for index, event in enumerate(solver["events"]):
        first = event["time"]
        keep |= abs(t - first) < 1.1 * dt
        if study == "Surge" or (study == "Fault" and index == 1):
            continue
        if study == "Lumped" and name != "Pi0":
            continue
        jumps = np.arange(first, t[-1], 300e-6) if study == "Bergeron" or name == "Pi0" else [first]
        for at in jumps:
            valid &= abs(t - at) > 1e-12
            keep |= abs(t - at) < 1.1 * dt
    np.savez(folder / "waveforms.npz", t=t, valid=valid, **voltage, **current)
    for suffix, columns in [("v", voltage), ("i", current)]:
        output = project.parent / f"{name}.{suffix}.ref.csv"
        with output.open("w", newline="\n") as stream:
            np.savetxt(stream, np.column_stack([t, *columns.values()])[keep & valid],
                       fmt="%.9g", delimiter=",", header="t," + ",".join(columns), comments="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", nargs="*", help="Project stems (default all)")
    args = parser.parse_args()
    paths = {p.stem: p for p in sorted(HERE.glob("*/reference/*.pscx"))}
    for name in args.projects or paths:
        export(paths[name], OUTPUT / name)
        print(name, flush=True)
