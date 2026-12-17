"""Write PSCAD 5 projects using GridParse and unfitted GridKit line parameters."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from gridparse.tools.pscad import document
from gridparse.tools.pscad.document import (
    Curve, Definition, Frame, Graph, Point, Port, Project, Ref, TLine, master, names,
)
from gridparse.tools.pscad.document.values import qty
from gridparse.tools.pscad.pages.draft import Draft
from gridparse.tools.pscad.studies.channels import FIXED

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[3]
PARAMETERS = ROOT / "build" / HERE.relative_to(ROOT) / "parameters"


def matrices(values, mode):
    if mode is not None:
        return values[mode, :, None, None]
    common = np.ones((3, 3)) / 3
    return values[0, :, None, None] * (np.eye(3) - common) + values[1, :, None, None] * common


def entered(name, frequency, Z, Y):
    # PSCAD manual Y,Z file, row-major entries at each frequency.
    n = Z.shape[1]
    grid = np.sort(np.append(frequency[::4], 60.0))

    def sample(x):
        return np.array([np.interp(grid, frequency, row) for row in x.reshape(len(frequency), -1).T]).T

    Z, Y = sample(Z), sample(Y)
    rows = [f"! {name} series impedance (ohm/m) and shunt admittance (S/m)",
            str(len(grid)), str(n)]
    for f, z, y in zip(grid, Z, Y, strict=True):
        rows.append(f"{f:.12E}")
        for a, b in zip(z.flat, y.flat, strict=True):
            rows.extend(f"{v:.12E}" for v in (a.real, a.imag, b.real, b.imag))
    return "\n".join(rows) + "\n"


def transmission(project, draft, name, ends, spec):
    line = Draft(master.ports)
    if spec is None:
        km, n = 90, 1
        line.place("master:Line_Berg_Options", (14, 10), BDamp=0, Interp1=1, Inflen=0)
        line.place("master:Line_ManualYZ", (36, 10), Name=name, NCond=1, PU=2,
                   RTP=0, ZTP=300, TTP=300e-6 / 90e3)
    else:
        kv, km, rho, mode = spec
        with np.load(PARAMETERS / f"{kv}_{rho}.npz") as data:
            f = data["F"]
            z = matrices(data["Z"], mode)
            y = matrices(data["Y"], mode)
        n = z.shape[1]
        file = names.filed(project.name, name)
        project.files[file] = entered(name, f, z, y)
        line.place("master:Line_FrePhase_Options", (14, 10), Interp1=1, Inflen=0,
                   FS=float(f[0]), FE=float(f[-1]), Numf=500, YMaxP=40, AMaxP=40, YMaxE=0.01, AMaxE=0.02, W1=1, W2=1000, W3=1)
        line.place("master:Line_ManualYZ", (42, 10), Name=name, NCond=n, PU=5, fname2=file, path2=0)
    project.definitions[name] = Definition(name, line.canvas, kind="line")
    draft.canvas.lines.append(TLine(name, ends, {"Freq": qty(60, "Hz"), "Length": qty(km, "km"),
                                                "Dim": str(n), "Mode": "1"}))


def signal(project, draft, name, at, label, body, kind="Real"):
    port = Port("Out", Point.at(4, 0), "output", datatype=kind)
    project.definitions[name] = Definition(name, ports=(port,), scripts=(("Fortran", body),))
    placed = draft.place(project.scoped(name), at)
    draft.label(placed["Out"], label)


def pulse(project, draft, devices, events, start):
    rs = devices["Rs"]["Z"]["D"][0][0]
    t = events[0]["time"]
    amplitude = events[0]["devices"]["src"]["u"][0] / 1000
    body = f"      $Out = 0.0D0\n      IF (TIME + 1.0D-12 .GE. {t:.12f}D0) THEN\n"
    body += f"        $Out = {amplitude:.16f}D0\n"
    if "poles" in devices["src"]:
        a, b = [-p[0] for p in devices["src"]["poles"]]
        tp = math.log(b/a) / (b-a)
        factor = 1 / (math.exp(-a*tp) - math.exp(-b*tp))
        body += (f"        $Out = $Out * {factor:.14f}D0 * "
                 f"(EXP(-{a:.1f}D0*(TIME-{t:.12f}D0)) - "
                 f"EXP(-{b:.1f}D0*(TIME-{t:.12f}D0)))\n")
    body += "      ENDIF\n"
    if len(events) == 2:
        body += f"      IF (TIME + 1.0D-12 .GE. {events[1]['time']:.12f}D0) $Out = 0.0D0\n"
    signal(project, draft, "Excitation", (7, 7), "Iref", body)
    y = 12 if devices["Rs"]["N"] == 3 else 14
    source = draft.place("master:src_ccin_1", (7, y), orient=1, Cntrl=1, Tc=0)
    draft.ground(source["B"])
    draft.label(source["Mag"], "Iref")
    if devices["Rs"]["N"] == 3:
        ports = draft.place("master:breakout", (12, 14), orient=4)
        draft.wire(source["A"], ports["N1"])
        for i in range(3):
            node = ports[f"N{i+1}"]
            r = draft.place("master:resistor", node, orient=3 if i == 0 else 2, R=rs)
            draft.ground(r["B"])
        draft.wire(ports["N"], start)
    else:
        draft.wire(source["A"], start)
        shunt(draft, start, rs)


def shunt(draft, at, resistance):
    r = draft.place("master:resistor", at + Point.at(0, 3), orient=1, R=resistance)
    draft.wire(at, r["A"])
    draft.ground(r["B"])


def ac(project, draft, devices, events, settle, start, end, groups):
    v = devices["V"]
    voltage = v["E"][0] * math.sqrt(3) / 1000
    phase = math.degrees(v["phi"][0]) + 90
    source = draft.place("master:source3", (6, 14), Name="Supply", Type=1, Ctrl=0,
                         Term=0, ZSeq=0, Imp=0, View=1, R1s=1/v["Y"]["D"][0][0],
                         Vm=voltage, Es=voltage, Ph=phase, F=60, F0=60, Tc=0)
    draft.ground(source["N"])
    on = settle + events[0]["time"]
    if "F" in devices:
        draft.wire(source["N3"], start)
        off = settle + events[1]["time"]
        body = (f"      $Out = 0\n      IF (TIME + 1.0D-12 .GE. {on:.10f}D0 .AND. "
                f"TIME + 1.0D-12 .LT. {off:.10f}D0) $Out = 1\n")
        signal(project, draft, "FaultCommand", (39, 7), "Apply", body, "Integer")
        phases = [1-x for x in events[0]["devices"]["S"]["open"]]
        fault = draft.place("master:tpflt", (50, 14), Ctype=0, View=1, OpCur=0, CLVL=0,
                            Grnd=1, RON=devices["F"]["Z"]["D"][0][0], ROFF=1e9,
                            A=phases[0], B=phases[1], C=phases[2], G=1)
        draft.label(fault["IS"], "Apply")
        draft.ground(fault["NN"])
        meter = draft.place("master:multimeter", (48, 14), MeasI=1, CurI="Isw")
        draft.wire(end, meter["A"])
        draft.wire(meter["B"], fault["N"])
        groups.append(("Isw", "kA", "Fault current", 6))
    else:
        body = f"      $Out = 1\n      IF (TIME + 1.0D-12 .GE. {on:.10f}D0) $Out = 0\n"
        signal(project, draft, "CloseCommand", (7, 7), "Open", body, "Integer")
        switch = draft.place("master:breaker3", (12, 14), NAME="Open", View=1, OPCUR=0,
                             RON=0.005, ROFF=1e9, BOpen1=1, BOpen2=1, BOpen3=1)
        draft.wire(source["N3"], switch["N2"])
        draft.wire(switch["N1"], start)


def ladder(draft, ends, sections):
    # Join the half shunts of adjacent lossless sections.
    dx = sections[0]["dx"]
    inductance = dx * sections[0]["Zp"]["E"][0][0]
    capacitance = dx * sections[0]["Yp"]["E"][0][0] * 1e6
    for j, at in enumerate(ends):
        draft.label(at, f"Pi{j * len(sections)}", electrical=True)
    for j in range(len(sections) + 1):
        row, col = divmod(j, 10)
        node = Point.at(5 + 5*col, 72 + row*8)
        if not col:
            draft.label(node, f"Pi{j}", electrical=True)
        c = capacitance / 2 if j in (0, len(sections)) else capacitance
        shunt = draft.place("master:capacitor", node + Point.at(0, 1), orient=1, C=c)
        draft.wire(node, shunt["A"])
        draft.ground(shunt["B"])
        if j == len(sections):
            if col:
                draft.label(node, f"Pi{j}", electrical=True)
            break
        coil = draft.place("master:inductor", node + Point.at(1, 0), L=inductance)
        draft.wire(node, coil["A"])
        next_node = node + Point.at(5, 0)
        draft.wire(coil["B"], next_node)
        if col == 9:
            draft.label(next_node, f"Pi{j+1}", electrical=True)


def channels(draft, groups, settle, duration):
    graphs = []
    for i, (name, units, title, bound) in enumerate(groups):
        pos = (8, 26 + 3*i)
        draft.label(pos, name)
        index = len(draft.canvas.components)
        draft.place("master:pgb", pos, Name="", Group=name, Scale=1, Units=units,
                    Min=-bound, Max=bound, **FIXED)
        graph = Graph([Curve(Ref("Main", index), group=name)])
        graph.params["title"] = f"{title} ({units})"
        graph.limits.update(ymin=str(-bound), ymax=str(bound))
        graphs.append(graph)
    frame = Frame(Point.at(16, 24), Point.at(40, 4 + 8*len(groups)), graphs)
    frame.limits.update(xmin=str(settle), xmax=str(settle + duration))
    draft.canvas.frames.append(frame)


def generate(path):
    group, name = path.parent.name, path.name.split(".")[0]
    case = ROOT / "cases/EMT/LineDistributed" / group / f"{name}.case.json"
    devices = {d["id"]: d["params"] for d in json.loads(case.read_text())["devices"]}
    solver = json.loads(path.read_text())
    dt = solver["dt_monitor"]
    # Resolve the steep leading edges independently of the reporting interval.
    divisions = {"Bergeron": 2, "Surge": 2, "Fault": 10, "Energization": 32}
    steps = {"Pi0": 2, "Pi80": 50, "Aerial25R100": 50}
    step = dt / steps.get(name, divisions.get(group, 20))
    if name.endswith("Fine"):
        step /= 2
    settle = 0.1 if "F" in devices else 0
    project = Project(name)
    project.settings.update(time_duration=f"{solver['tmax'] + settle:.12g}",
                            time_step=f"{step * 1e6:.12g}", sample_step=f"{dt * 1e6:.12g}",
                            PlotType="2", SnapTime=str(settle))
    draft = Draft(lambda key: master.ports(key) if key.startswith("master:") else
                  {p.name: p.at for p in project.definitions[key.split(":")[1]].ports})
    draft.note((26, 2), f"GridKit EMT   /   {group}   /   {name}")
    start, end = Point.at(16, 14), Point.at(44, 14)
    for at, bus in [(start, 1), (end, 2)]:
        draft.label(at, f"B{bus}", electrical=True)
    left = draft.place("master:multimeter", (19, 14), MeasI=1, CurI="I1", MeasV=1, VolI="V1")
    right = draft.place("master:multimeter", (41, 14), MeasI=1, CurI="I2", MeasV=1, VolI="V2")
    draft.wire(start, left["A"])
    draft.wire(right["B"], end)
    groups = [("V1", "kV", "Sending voltage", 2), ("V2", "kV", "Receiving voltage", 2),
              ("I1", "kA", "Sending current", 0.02), ("I2", "kA", "Receiving current", 0.02)]
    lines = json.loads((PARAMETERS / f"{name}.json").read_text())
    if "V" in devices:
        groups = [(k, u, title, 600 if u == "kV" else 6) for k, u, title, _ in groups]
        ac(project, draft, devices, solver["events"], settle, start, end, groups)
    else:
        pulse(project, draft, devices, solver["events"], start)
        groups.append(("Iref", "kA", "Source injection", 0.04))
    if "L0" in devices:
        ladder(draft, (left["B"], right["A"]), [d for d in devices.values() if "dx" in d])
    elif "L2" in lines:
        junction = draft.place("master:multimeter", (30, 14), MeasI=1, CurI="I3", MeasV=1, VolI="V3")
        transmission(project, draft, "L", (left["B"], junction["A"]), lines["L"])
        transmission(project, draft, "L2", (junction["B"], right["A"]), lines["L2"])
        groups += [("V3", "kV", "Junction voltage", 2), ("I3", "kA", "Junction current", 0.02)]
    else:
        transmission(project, draft, "L", (left["B"], right["A"]), lines.get("L"))
    if "R" in devices:
        shunt(draft, end, devices["R"]["Z"]["D"][0][0])
    channels(draft, groups, settle, solver["tmax"])
    project.definitions["Main"] = Definition("Main", draft.canvas)
    target = path.parent / "reference" / f"{name}.pscx"
    document.write(project, target)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", nargs="*", help="Project stems (default all)")
    args = parser.parse_args()
    paths = {p.name.split(".")[0]: p for p in sorted(HERE.glob("*/*.solver.json"))}
    for stem in args.projects or paths:
        path = generate(paths[stem])
        print(path.name)
