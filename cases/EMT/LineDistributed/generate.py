"""Generate the distributed line cases and validation inputs."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from parameters import F, Line, distributed, pairs, parameters


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
VALIDATION = Path("examples/EMT/Validation/LineDistributed")
PARAMETERS = ROOT / "build" / VALIDATION / "parameters"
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


@cache
def sweep(kv, rho):
    Z, Y, _ = parameters(kv, rho)
    np.savez(PARAMETERS / f"{kv}_{rho}.npz", F=F, Z=Z, Y=Y)


# Relative maximum voltage errors allowed by TransientSimulation.
TOLERANCE = {
    "Bergeron": 1e-7, "Lumped": 6e-3, "Pulse": 5e-3, "Propagation": 8e-3,
    "Coupling": 2e-3, "Surge": 2e-4, "Junction": 2e-3, "Energization": 0.01, "Fault": 5e-3,
}


def formatted(value, indent=""):
    """Keep short vectors and complex pairs together in the case files."""
    text = json.dumps(value, allow_nan=False)
    if len(indent) + len(text) <= 110:
        return text
    inner = indent + "  "
    if isinstance(value, dict):
        left, right = "{", "}"
        rows = [f'"{key}": {formatted(v, inner)}' for key, v in value.items()]
    else:
        left, right = "[", "]"
        rows = [formatted(v, inner) for v in value]
    return left + "\n" + inner + (",\n" + inner).join(rows) + "\n" + indent + right


def write(name, n, base, devices, state, volts, events, stop, dt, tol, monitor=(1, 2), lines=()):
    group, name = name.split("/")
    # The PSCAD writer needs the unfitted line data, including the selected mode.
    geometry = {}
    for label, fd, mode in lines:
        sweep(fd.kv, fd.rho)
        geometry[label] = (fd.kv, fd.km, fd.rho, mode)
    (PARAMETERS / f"{name}.json").write_text(json.dumps(geometry))
    case = HERE / group
    example = ROOT / VALIDATION / group
    case.mkdir(exist_ok=True)
    (example / "reference").mkdir(parents=True, exist_ok=True)
    buses = [{"class": "Bus", "number": bus, "params": {"N": n, "kv": base / 1e3},
              "mon": ["v"] if bus in monitor else []} for bus in volts]
    system = {"params": {"freq_base": 60, "va_base": base**2 / Z}, "buses": buses, "devices": devices}
    initial = {"frequency": 60, "buses": {i: {"v": v} for i, v in volts.items()}, "devices": state}
    solver = {"system_model_file": f"{name}.case.json", "state_file": f"{name}.state.json", "dt_monitor": dt,
              "rel_tol": tol, "suppress_algebraic_errors": False, "tmax": stop,
              "events": events, "output_file": f"{name}.csv",
              "reference_file": f"reference/{name}.v.ref.csv",
              "error_tolerance": TOLERANCE["Bergeron" if name == "Pi0" else group]}
    (case / f"{name}.case.json").write_text(formatted(system) + "\n")
    (case / f"{name}.state.json").write_text(formatted(initial) + "\n")
    (example / f"{name}.solver.json").write_text(formatted(solver) + "\n")


def lossless():
    return distributed(1, gain(1, 1 / Z), [{"tau": TAU, "H": gain(1, 1)}])


def pulse(name, fd, rs, rl, width=PULSE, stop=1.4e-3, dt=0.5e-6,
          sections=0, tol=1e-6, shape=None, second=None, mode=0):
    n = 3 if mode is None else 1
    lines = []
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
        model = fd.model(mode) if fd else lossless()
        if fd:
            lines.append(("L", fd, mode))
        devices.append(line(model, bus2=3 if second else 2))
        state["L"] = {"i_ref1": zero, "i_ref2": zero}
        if second:
            volts[3] = zero
            devices.append(line(second.model(mode), "L2", bus1=3))
            lines.append(("L2", second, mode))
            state["L2"] = {"i_ref1": zero, "i_ref2": zero}
    events = [{"time": STEP, "devices": {"src": {"u": [SOURCE / rs] + zero[1:]}}}]
    if width:
        events.append({"time": STEP + width, "devices": {"src": {"u": zero}}})
    write(name, n, SOURCE, devices, state, volts, events, stop, dt, tol,
          monitor=(1, 2, 3) if second else (1, 2), lines=lines)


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
    write(name, 3, PEAK, devices, state, volts, events, stop, 2e-6, tol, lines=[("L", fd, None)])


ANGLES = range(-90, 91, 5)


def closing(degrees):
    return f"Energization/Close{degrees + 90:03d}"


def main():
    PARAMETERS.mkdir(exist_ok=True, parents=True)
    for load in (None, 900, 300, 75):
        pulse(f"Bergeron/Step{load or 'Open'}", None, 100, load, width=None, stop=3.2e-3, dt=2e-6)
    for sections in (0, 1, 5, 20, 80):
        pulse(f"Lumped/Pi{sections}", None, Z, Z, sections=sections)
    errors = []
    for kv in (138, 345, 765, "cable"):
        fd = Line(kv, 80)
        errors.append(fd.check())
        pulse(f"Pulse/Pulse{str(kv).title()}", fd, fd.z[0], fd.z[0], dt=0.1e-6)
    for km, rho in [(25, 100), (80, 100), (200, 100), (80, 10), (80, 1000)]:
        fd = Line(345, km, rho)
        errors.append(fd.check())
        for mode in (0, 1):
            pulse(f"Propagation/{['Aerial', 'Earth'][mode]}{km}R{rho}", fd, Z, Z, dt=0.1e-6, mode=mode)
    cable, overhead = Line("cable", 80), Line(345, 80)
    for slow in (False, True):
        for label, fd, mode in [("cable", cable, 0), ("aerial", overhead, 0), ("earth", overhead, 1)]:
            z = fd.z[mode]
            pulse(f"Surge/{'Slow' if slow else 'Fast'}{label.title()}", fd, z, z, width=None, mode=mode,
                  stop=7e-3 if slow else 1e-3, dt=1e-6 if slow else 0.05e-6, shape=surge(slow))
    for name, left, right in [("Junction/OverheadCable", overhead, cable), ("Junction/CableOverhead", cable, overhead)]:
        pulse(name, left, left.z[0], right.z[0], dt=0.2e-6, second=right)
    pulse("Coupling/PhasePulse", overhead, Z, Z, mode=None, dt=0.1e-6)
    pulse("Coupling/PhasePulseFine", overhead, Z, Z, mode=None, dt=0.1e-6, tol=1e-7)
    fd = Line(345, 150)
    errors.append(fd.check())
    print("Maximum fit errors in Yc (relative) and H (absolute)", np.max(errors, axis=0))
    for angle in ANGLES:
        ac(closing(angle), fd, angle=np.deg2rad(angle))
    ac("Fault/FaultAG", fd, fault=[0, 1, 1])
    ac("Fault/FaultABC", fd, fault=[0, 0, 0])
    ac("Fault/FaultAGFine", fd, fault=[0, 1, 1], tol=1e-7)


if __name__ == "__main__":
    main()
