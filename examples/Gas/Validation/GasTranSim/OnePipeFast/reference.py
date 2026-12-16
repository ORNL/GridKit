#!/usr/bin/env python3
"""Write GasTranSim output as the OnePipeFast reference CSV.

After simulating this folder with ../simulate.jl:

    python reference.py path/to/output.json

The rows follow the GridKit output, which repeats each event time. Values are
per unit on the system gas bases of the case.
"""

import json
import sys
from pathlib import Path

import numpy as np

solver_path = Path(__file__).resolve().parents[2] / "OnePipeFast" / "OnePipeFast.solver.json"
solver = json.loads(solver_path.read_text())
case_path = Path(__file__).resolve().parents[5] / "cases" / "Gas" / "Toy" / solver["system_model_file"]
params = json.loads(case_path.read_text())["params"]
gts = json.loads(Path(sys.argv[1]).read_text())
pipe = gts["pipes"]["1"]

dt = solver["dt_monitor"]
time = np.asarray(gts["time_points"])
samples = np.arange(0.0, solver["tmax"] + dt / 2, dt)
samples = np.sort(np.concatenate([samples, [event["time"] for event in solver["events"]]]))
index = np.searchsorted(time, samples - 1e-6)
if not np.allclose(time[index], samples, rtol=0.0, atol=1e-6):
    raise ValueError("GasTranSim output times do not include every GridKit sample")

columns = {
    "TradingHub_2_p": np.asarray(pipe["out_pressure"])[index] / params["pressure_base"],
    "Pipe_GP_1_2_mout1": (0.0 - np.asarray(pipe["in_flow"])[index]) / params["mass_flow_base"],
}
data = np.column_stack([samples, *columns.values()])
reference = solver_path.parent / solver["reference_file"]
np.savetxt(reference, data, fmt="%.12e", delimiter=",", header=",".join(["t", *columns]), comments="")
print(f"Saved {reference}")
