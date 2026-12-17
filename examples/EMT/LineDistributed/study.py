"""Run the LineDistributed response cases with GridKit TransientSimulation."""

import json
import subprocess
from pathlib import Path

import numpy as np

from parameters import Line, distributed, pairs


HERE = Path(__file__).resolve().parent
BUILD = HERE.parents[2] / "build"
EXE = BUILD / "application/EMT/TransientSimulation"
WORK = BUILD / "examples/EMT/LineDistributed"
STEP = 100e-6
TAU = 300e-6
Z = 300
PULSE = 120e-6
SOURCE = 1000
FAST = (14600, 2468000)
SLOW = (317, 16000)
OMEGA = 2 * np.pi * 60
PEAK = 345e3 * np.sqrt(2 / 3)


def gain(n, value):
    return {"D": (np.eye(n) * value).tolist()}


def resistor(n, name, bus, r):
    return {"class": "LoadZ", "id": name, "buses": {"bus": bus}, "params": {"N": n, "Z": gain(n, r)}}


def line(params, name="L", bus1=1, bus2=2):
    return {"class": "LineDistributed", "id": name, "buses": {"bus1": bus1, "bus2": bus2},
            "params": params, "mon": ["i_c1", "i_c2", "i_inc1", "i_inc2"]}


def run(name, n, base, devices, state, volts, events, stop, dt, tol, monitor=(1, 2)):
    path = WORK / name
    path.mkdir(parents=True, exist_ok=True)
    buses = [{"class": "Bus", "number": bus, "params": {"N": n, "kv": base / 1e3},
              "mon": ["v"] if bus in monitor else []} for bus in volts]
    system = {"params": {"freq_base": 60, "va_base": base**2 / Z}, "buses": buses, "devices": devices}
    initial = {"frequency": 60, "buses": {i: {"v": v} for i, v in volts.items()}, "devices": state}
    solver = {"system_model_file": "case.json", "state_file": "state.json", "dt_monitor": dt,
              "rel_tol": tol, "suppress_algebraic_errors": False, "tmax": stop,
              "events": events, "output_file": "mon.csv"}
    for filename, doc in [("case", system), ("state", initial), ("solver", solver)]:
        (path / f"{filename}.json").write_text(json.dumps(doc, allow_nan=False))
    with (path / "run.log").open("w") as log:
        result = subprocess.run([EXE, "solver.json"], cwd=path, stdout=log, stderr=subprocess.STDOUT, timeout=180)
    if result.returncode:
        raise RuntimeError(f"{name}\n{(path / 'run.log').read_text()[-1300:]}")
    t = np.loadtxt(path / "mon.csv", delimiter=",", skiprows=1, usecols=0)
    assert abs(t[-1] - stop) < 1e-10, name
    print(name, len(t), flush=True)


def lossless():
    return distributed(1, gain(1, 1 / Z), [{"tau": TAU, "H": gain(1, 1)}])


def pulse(name, model, rs, rl, width=PULSE, stop=1.4e-3, dt=0.5e-6,
          sections=0, tol=1e-6, shape=None, second=None):
    n = model["N"]
    zero = [0] * n
    src = {"class": "VectorFit", "id": "src", "outputs": {"y": 1}, "params": shape or gain(n, 1)}
    devices = [src, resistor(n, "Rs", 1, rs)]
    state = {"src": {"u": zero, "y": zero}, "Rs": {"i": zero}}
    volts = {1: zero, 2: zero}
    if rl is not None:
        devices.append(resistor(n, "R", 2, rl))
        state["R"] = {"i": zero}
    if sections:
        nodes = [1] + list(range(3, 2 + sections)) + [2]
        volts = {i: zero for i in nodes}
        params = {"N": 1, "K": 1, "conductors": [1], "dx": 90e3 / sections,
                  "Zp": {"E": [[Z / 3e8]]}, "Yp": {"E": [[1 / (Z * 3e8)]]}}
        for k, (i, j) in enumerate(zip(nodes, nodes[1:])):
            devices.append({"class": "LineLumped", "id": f"L{k}", "buses": {"bus1": i, "bus2": j},
                            "params": params})
            state[f"L{k}"] = {"i12": zero}
    else:
        devices.append(line(model, bus2=3 if second else 2))
        state["L"] = {"i_ref1": zero, "i_ref2": zero}
        if second:
            volts[3] = zero
            devices.append(line(second, "L2", bus1=3))
            state["L2"] = {"i_ref1": zero, "i_ref2": zero}
    events = [{"time": STEP, "devices": {"src": {"u": [SOURCE / rs] + zero[1:]}}}]
    if width:
        events.append({"time": STEP + width, "devices": {"src": {"u": zero}}})
    run(name, n, SOURCE, devices, state, volts, events, stop, dt, tol,
        monitor=(1, 2, 3) if second else (1, 2))


def surge(slow):
    # Step response of a difference of two first-order filters.
    a, b = SLOW if slow else FAST
    tp = np.log(b / a) / (b - a)
    scale = 1 / (np.exp(-a * tp) - np.exp(-b * tp))
    return {"poles": [[-a, 0], [-b, 0]], "residues": [[[[-a * scale, 0], [b * scale, 0]]]]}


CLOSE = 1e-3
FAULT = 4e-3
OPEN = 15e-3


def ac(name, fd, angle=0, fault=None, tol=1e-6):
    rs, rl = 25, 375
    zero = [0] * 3
    t = FAULT if fault else CLOSE
    phi = np.array([0, -2, 2]) * np.pi / 3 + angle - OMEGA * t
    E = PEAK * np.exp(1j * phi)
    source = {"class": "VoltageSource", "id": "V", "buses": {"bus": 1 if fault else 3},
              "params": {"N": 3, "E": [PEAK / np.sqrt(2)] * 3, "omega": OMEGA,
                         "phi": phi.tolist(), "Y": gain(3, 1 / rs)}}
    switch = {"class": "Switch", "id": "S", "mon": ["i12"], "params": {"N": 3},
              "buses": {"bus1": 2, "bus2": 3} if fault else {"bus1": 3, "bus2": 1}}
    devices = [source, line(fd.model()), switch]
    state = {"S": {"open": [1] * 3, "i12": zero}}
    if fault:
        # Balanced pre-fault solution, including both travelling waves.
        yc, H = fd.response(1j * OMEGA)
        y, h = yc[0], H[0]
        gamma = (rl * y - 1) / (rl * y + 1)
        a = E / (1 + gamma * h**2 + rs * y * (1 - gamma * h**2))
        v1, v2 = a * (1 + gamma * h**2), a * h * (1 + gamma)
        volts = {1: pairs(v1), 2: pairs(v2), 3: zero}
        devices += [resistor(3, "R", 2, rl), resistor(3, "F", 3, 8)]
        state["V"] = {"i": pairs((E - v1) / rs)}
        state["L"] = {"i_ref1": pairs(2 * y * a), "i_ref2": pairs(2 * y * gamma * a * h)}
        state["R"] = {"i": pairs(-v2 / rl)}
        state["F"] = {"i": zero}
        events = [{"time": FAULT, "devices": {"S": {"open": fault}}},
                  {"time": OPEN, "devices": {"S": {"open": [1] * 3}}}]
        stop = 36e-3
    else:
        volts = {1: zero, 2: zero, 3: pairs(E)}
        state["V"] = {"i": zero}
        state["L"] = {"i_ref1": zero, "i_ref2": zero}
        events = [{"time": CLOSE, "devices": {"S": {"open": zero}}}]
        stop = 22e-3
    run(name, 3, PEAK, devices, state, volts, events, stop, 2e-6, tol)


ANGLES = range(-90, 91, 5)


def closing(degrees):
    return f"close-{degrees + 90:03d}"


def main():
    for load in (None, 900, 300, 75):
        pulse(f"step-{load or 'open'}", lossless(), 100, load, width=None, stop=3.2e-3, dt=2e-6)
    for sections in (0, 1, 5, 20, 80):
        pulse(f"pi-{sections}", lossless(), Z, Z, sections=sections)
    errors = []
    for kv in (138, 345, 765, "cable"):
        fd = Line(kv, 80)
        errors.append(fd.check())
        pulse(f"pulse-{kv}", fd.model(0), fd.z[0], fd.z[0], dt=0.1e-6)
    for km, rho in [(25, 100), (80, 100), (200, 100), (80, 10), (80, 1000)]:
        fd = Line(345, km, rho)
        errors.append(fd.check())
        for mode in (0, 1):
            pulse(f"mode-{km}-{rho}-{mode}", fd.model(mode), Z, Z, dt=0.1e-6)
    cable, overhead = Line("cable", 80), Line(345, 80)
    for slow in (False, True):
        for label, fd, mode in [("cable", cable, 0), ("air", overhead, 0), ("earth", overhead, 1)]:
            z = fd.z[mode]
            pulse(f"{'slow' if slow else 'fast'}-{label}", fd.model(mode), z, z, width=None,
                  stop=7e-3 if slow else 1e-3, dt=1e-6 if slow else 0.05e-6, shape=surge(slow))
    for name, left, right in [("overhead-cable", overhead, cable), ("cable-overhead", cable, overhead)]:
        pulse(name, left.model(0), left.z[0], right.z[0], dt=0.2e-6, second=right.model(0))
    pulse("phases", overhead.model(), Z, Z, dt=0.1e-6)
    pulse("phases-fine", overhead.model(), Z, Z, dt=0.1e-6, tol=1e-7)
    fd = Line(345, 150)
    errors.append(fd.check())
    print("Maximum fit errors in Yc (relative) and H (absolute)", np.max(errors, axis=0))
    for angle in ANGLES:
        ac(closing(angle), fd, angle=np.deg2rad(angle))
    ac("slg", fd, fault=[0, 1, 1])
    ac("three", fd, fault=[0, 0, 0])
    ac("slg-fine", fd, fault=[0, 1, 1], tol=1e-7)


if __name__ == "__main__":
    main()
