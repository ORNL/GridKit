"""Prepare the Texas wind study in the ACTIVSg2000 build directory."""

import csv
import json
import math
from collections import Counter
from copy import deepcopy
from pathlib import Path


SITES = {
    "midland_ms": (1050, 1051, 1052, 1072, 1073, 1074, 1075, 1078, 1080),
    "victoria_ms": (4030, 7024, 7045, 7046, 7064, 7065, 7098, 7099, 7307, 7308, 7310, 7311),
    "corpus_christi_ms": (4058, 4059, 4060, 4061, 4062, 4063, 4082, 4083, 4084, 4085, 4160, 4161, 4162),
}


def voltage_reference(v):
    """Invert the REPCE voltage reference limiter at the operating point."""
    lo = math.log1p(-math.exp(-240 * (v - 0.95)))
    hi = math.log1p(-math.exp(-240 * (1.05 - v)))
    return v + (lo - hi) / 240


def initial_pitch(params, speed, mw):
    """Solve the rated-speed Aerodynamics power equation on the falling pitch curve."""
    radius = params["radius"]
    ratio = radius * params["omega_rated"] / speed
    scale = 0.5 * params["rho"] * math.pi * radius**2 * params["turbines"] * speed**3 / 1e6

    def power(pitch):
        z = 1 / (ratio + 0.08 * pitch) - 0.035 / (1 + pitch**3)
        cp = 0.5176 * (116 * z - 0.4 * pitch - 5) * math.exp(-21 * z) + 0.0068 * ratio
        return scale * max(cp, 0)

    lo, hi = 1.0, 30.0
    if not power(lo) >= mw >= power(hi):
        raise ValueError(f"Cannot supply {mw} MW at {speed} m/s")
    for _ in range(55):
        pitch = (lo + hi) / 2
        if power(pitch) > mw:
            lo = pitch
        else:
            hi = pitch
    return pitch


def prepare():
    case = json.loads(Path("ACTIVSg2000.case.json").read_text())
    state = json.loads(Path("ACTIVSg2000.state.json").read_text())
    solver = json.loads(Path("TexasWind.solver.json").read_text())
    source, = solver["inputs"]
    with Path(source["file_name"]).open() as stream:
        first = next(csv.DictReader(stream))
    base = case["params"]["va_base"] / 1e6
    devices = {d["id"]: d for d in case["devices"]}
    values = state["devices"]
    template = [d for d in devices.values() if d["id"].startswith("1050_wind_rotor_")
                or d["id"] in ("1050_wind_aerodynamics", "1050_pmu")]
    signals = {s["signal_id"]: s["name"] for s in case["signals"]}

    def scale_machine(bus, scale):
        for kind, rating, keys in (("genrou", "mva", ("ir", "ii", "pmech")),
                                   ("tgov1", "Trate", ("pref", "pmech"))):
            name = f"{bus}_1_{kind}"
            params = devices[name]["params"]
            params[rating] = scale(params[rating])
            for key in keys:
                values[name][key] = scale(values[name][key])

    # Recombine the two demonstration plants before allocating the new fleet.
    for bus in (1050, 7310):
        scale_machine(bus, lambda x: x / 0.8)

    case["devices"] = [d for d in devices.values() if "_wind_" not in d["id"] and d["class"] != "Pmu"]
    state["devices"] = {d["id"]: values[d["id"]] for d in case["devices"] if d["id"] in values}
    case["signals"] = [s for s in case["signals"] if "_wind_" not in s["name"] and not s["name"].endswith("_freq")]
    for name, signal in source["signal_map"].items():
        case["signals"].append({"signal_id": signal, "name": name})
    for bus in case["buses"]:
        bus["mon"] = ["Vm"]
    regulators = Counter(d["ports"]["bus"] for d in case["devices"] if d["class"] in ("Genrou", "Gensal"))
    regulators.update(bus for buses in SITES.values() for bus in buses)
    for device in case["devices"]:
        if device["class"] in ("Genrou", "Gensal"):
            device["mon"] = ["omega", "p"]
        elif device["class"] == "Ieeet1" and regulators[device["ports"]["bus"]] > 1:
            # Use automatic Ke where multiple controllers regulate the same voltage.
            bus = state["buses"][str(device["ports"]["bus"])]
            exciter = values[device["id"]]
            params = device["params"]
            params["Ke"] = 0.0
            exciter["vref"] = math.hypot(bus["Vr"], bus["Vi"]) + params["Vrmax"] / (10 * params["Ka"]) - exciter["vs"]
            device["mon"] = ["efd"]
        elif device["class"] == "Branch":
            device.pop("mon", None)

    total = 0
    rotor_template = devices["1050_wind_aerodynamics"]
    for station, buses in SITES.items():
        speed = float(first[station])
        fraction = 0.125 if station == "midland_ms" else 0.45
        for bus in buses:
            gen = f"{bus}_1_genrou"
            vr, vi = (state["buses"][str(bus)][axis] for axis in ("Vr", "Vi"))
            v = math.hypot(vr, vi)
            injection = values[gen]
            mw = base * (vr * injection["ir"] + vi * injection["ii"])
            share = min(fraction, 300 / mw)
            ir, ii = share * injection["ir"], share * injection["ii"]
            p, q = vr * ir + vi * ii, vi * ir - vr * ii
            scale_machine(bus, lambda x: x * (1 - share))

            turbines = round(p * base / 1.6)
            total += turbines
            rotor = dict(rotor_template["params"], turbines=turbines)
            pitch = initial_pitch(rotor, speed, p * base)
            point = dict(ir=ir, ii=ii, p=p, pe=p, pbranch=p, pref=p, pmech=p, pord=p, pext=p,
                         q=q, qgen=q, qbranch=q, qref=q, qext=q, ipcmd=p / v, iqcmd=q / v,
                         windspeed=speed, pitch=pitch, vref=voltage_reference(v))
            links = {rotor_template["ports"]["windspeed"]: source["signal_map"][station]}
            for original in template:
                unit = deepcopy(original)
                name = unit["id"] = original["id"].replace("1050_", f"{bus}_")
                for port, signal in original["ports"].items():
                    if port == "bus":
                        unit["ports"][port] = bus
                        continue
                    if signal not in links:
                        links[signal] = len(case["signals"])
                        label = signals[signal].replace("1050_", f"{bus}_")
                        case["signals"].append({"signal_id": links[signal], "name": label})
                    unit["ports"][port] = links[signal]
                if unit["class"] == "Aerodynamics":
                    unit["params"] = rotor
                if unit["class"] == "Repce":
                    unit["params"]["RefFlag"] = 1
                for key in ("mva", "mva1"):
                    if key in unit["params"]:
                        unit["params"][key] = 2.0 * turbines
                case["devices"].append(unit)
                state["devices"][name] = {k: point.get(k, v) for k, v in values[original["id"]].items()}

    print(f"{sum(map(len, SITES.values()))} plants, {total} turbines")
    for key, obj in (("system_model_file", case), ("state_file", state)):
        Path(solver[key]).write_text(json.dumps(obj, indent=2) + "\n")


if __name__ == "__main__":
    prepare()
