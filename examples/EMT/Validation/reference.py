#!/usr/bin/env python3
"""Export the validation references from GridParse PSCAD channel CSVs."""

import argparse
import csv
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def read(path, columns=None):
    """Read only the required channels from wide monitor files."""
    with path.open() as stream:
        header = stream.readline().strip().split(",")
        names = ["t", *columns] if columns is not None else header
        data = np.loadtxt(stream, delimiter=",", usecols=[header.index(k) for k in names])
    if not np.isfinite(data).all() or (np.diff(data[:, 0]) < 0).any():
        raise ValueError(f"Invalid samples in {path}")
    return dict(zip(names, data.T))


def samples(data, times):
    """Use the first monitor row at each reference time, including events."""
    i = np.searchsorted(data["t"], times - 1e-9)
    if i[-1] >= len(data["t"]) or np.max(np.abs(data["t"][i] - times)) > 1e-9:
        raise ValueError("Missing monitor sample at a reference time")
    return {key: y[i] for key, y in data.items()}


def means(data, width, stop):
    """Average 10 µs samples in (start, end] and label each interval by its midpoint."""
    n = round(width / 1e-5)
    t = np.arange(1, round(stop / 1e-5) + 1) * 1e-5
    d = samples(data, t)
    d["t"] = t - 0.5e-5
    return {key: y.reshape(-1, n).mean(axis=1) for key, y in d.items()}


def powers(case, data, pscad):
    """Three-phase source and sending-end complex power over the final six cycles."""
    freq = case["params"]["freq_base"]
    t = data["t"]
    keep = t >= t[-1] - 6 / freq - 1e-9
    t = t[keep]
    kernel = (2 / (t[-1] - t[0])) * np.exp(-2j * np.pi * freq * t)

    def fundamental(channel):
        z = data[channel][keep] * kernel
        return np.sum((z[1:] + z[:-1]) * np.diff(t)) / 2

    result = {}
    for dev in case["devices"]:
        if not dev.get("mon"):
            continue
        name, params = dev["id"], dev["params"]
        if dev["class"] == "Pmu":
            if pscad:
                s = (data[name + "_Pmw"] + 1j * data[name + "_Qmvar"]) * 1e6
            else:
                s = data[f"Pmu_{name}_p"] + 1j * data[f"Pmu_{name}_q"]
            result[name] = np.mean(s[keep])
            continue
        a, b = dev["buses"]["bus1"], dev["buses"]["bus2"]
        if pscad:
            v = fundamental(f"{name}_{a}_Va")
            i = fundamental(f"{name}_{a}_Ia")
        else:
            v = fundamental(f"Bus_{a}_v[1]")
            if dev["class"] == "Transformer":
                base = np.sqrt(2 / 3) * case["params"]["va_base"] / params["V1"]
                i = base * fundamental(f"Transformer_{name}_iw1[1]")
            else:
                shunt = 1j * np.pi * freq * params["dx"] * params["Yp"]["E"][0][0]
                i = fundamental(f"LineLumped_{name}_i12[1]") + shunt * v
        result[f"{a}-{b}"] = 1.5 * v * np.conj(i)
    return result


def export(project, runs):
    name = project.stem
    folder = project.parent
    data = read(runs / name / (name + ".csv"))
    t = data["t"]
    settings = ET.parse(project).find("paramlist[@name='Settings']")
    stop = float(settings.find("param[@name='time_duration']").get("value"))
    dt = float(settings.find("param[@name='sample_step']").get("value")) * 1e-6
    if len(t) != int((stop + 1e-9) / dt) or not np.allclose(t, dt * np.arange(1, len(t) + 1), rtol=0, atol=1e-9):
        raise ValueError(f"Recording does not cover the sample times in {project.name}")

    def save(stem, channels, start=0, stop=t[-1], step=1, width=None):
        selected = {"t": t}
        for column, channel in channels.items():
            scale = 1e6 if channel.endswith(("_Pmw", "_Qmvar", "_Pdc")) else 1
            selected[column] = data[channel] * scale
        if width:
            selected = means(selected, width, stop)
        keep = np.flatnonzero((selected["t"] > start + 1e-9) & (selected["t"] <= stop + 1e-9))
        values = np.column_stack(list(selected.values()))[keep[step - 1::step]]
        np.savetxt(folder / f"{stem}.ref.csv", values, delimiter=",", fmt="%.10g",
                   header=",".join(selected), comments="")

    stem = name.replace("_", ".")
    if name.startswith("IEEE"):
        case = Path(__file__).resolve().parents[3] / "cases" / "EMT" / name / f"{name}.case.json"
        power = powers(json.loads(case.read_text()), data, True)
        with (folder / f"{name}.power.ref.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["terminal", "p", "q"])
            for tag, s in power.items():
                writer.writerow([tag, f"{s.real:.10g}", f"{s.imag:.10g}"])
        bus = 65 if name == "IEEE118" else 1
        save(stem, {f"Pmu_gen{bus}_p": f"gen{bus}_Pmw"}, step=1 if name == "IEEE118" else 5)

    elif name.startswith("ReintegrateRLC"):
        save(stem, {"Bus_1_v": "V01", "Bus_2_v": "V54", "VoltageSource_battery_i": "Isupply",
                    "LineLumped_L21_i12": "I21", **{f"LineLumped_L43_i12[{j}]": f"I43{j}"
                                                   for j in range(1, 4)}}, start=0.01)
    elif name == "ReintegratePV":
        save(stem + ".dc", {"vpv": "PV_VlowBus", "vdc": "PV_Vlink", "DcDc_boost_i": "PV_ILow"},
             width=0.01)
        save(stem + ".ac", {"Bridge_inverter_vo[1]": "PV_VcA", "Bridge_inverter_ig[1]": "PV_Ia",
                            "Bridge_inverter_i[1]": "PV_Ibridge", "Bridge_inverter_i[2]": "PV_IbridgeB",
                            "Bridge_inverter_i[3]": "PV_IbridgeC"}, start=2.96)
    elif name.startswith("MARSReduced"):
        save(stem, {"Pmu_pcc_p": "MMC_Pmw", "Pmu_pcc_q": "MMC_Qmvar",
                    "Pmu_pcc_vrms": "MMC_Vrms", "Mmc_plant_idc": "MMC_Idc"}, stop=0.1)
        save(stem + ".steady", {"Bus_3_v[1]": "MMC_Va", "Mmc_plant_i[1]": "MMC_Ia",
                                "pdc": "MMC_Pdc"}, start=2.95)
    elif name == "Pittsburg_Cells":
        channels = {}
        for arm, side in enumerate(("Up", "Down")):
            for j, kind in [(1, "PV"), (112, "ESS"), (149, "Normal")]:
                channels[f"Mmc_plant_vc[{250 * arm + j}]"] = f"MMC_{side}{kind}"
        save("MARSPittsburg.Cells", channels)
    elif name == "Pittsburg_Switched":
        save("MARSPittsburg.Switched", {"Mmc_plant_idc": "MMC_Idc", "Mmc_plant_il[1]": "MMC_PVamp",
              "Mmc_plant_il[2]": "MMC_ESSamp", **{f"Mmc_plant_ic[{j}]": "MMC_Icir" + phase
                                                  for j, phase in enumerate("ABC", 1)}})
    elif name.startswith("Pittsburg_"):
        fault, on = ("ThreePhaseFault", 3.5) if "_ABC" in name else ("LineToLineFault", 8.0)
        suffix = ".VSG" if name.endswith("_VSG") else ""
        save(f"MARSPittsburg.{fault}{suffix}",
             {"Pmu_pcc_vrms": "MMC_Vrms", "Pmu_pcc_p": "MMC_Pmw", "Pmu_pcc_q": "MMC_Qmvar",
              "Mmc_plant_idc": "MMC_Idc", "Mmc_plant_ic[1]": "MMC_IcirA",
              "Mmc_plant_vavg[1]": "MMC_VmeanUpA"}, start=on - 0.1, stop=on + 0.5)
    elif name.startswith("XFC15_"):
        save(stem + ".vrms", {"Pmu_meter1A_vrms": "xfc1A_Vrms"}, start=0.05, step=10)
        save(stem + ".p", {"Pmu_meter1A_p": "xfc1A_Pmw", "Pmu_poc_p": "POC1_Pmw"}, step=10)
        save(stem + ".dc", {"vdc": "xfc1A_Vlink", "DcDc_xfc1A_dc_i": "xfc1A_ILow"}, start=0.05, width=0.001)
        save(stem + ".pwm", {"Bridge_xfc1A_vo[1]": "xfc1A_VcA", "DcDc_xfc1A_dc_i": "xfc1A_ILow"},
             start=0.198, stop=0.202)
    elif name.startswith("XFC150_"):
        line = "Pi" if name.endswith("_Pi") else "Bergeron"
        save(f"XFC150.{line}", {"LineLumped_ds1_main_i12[1]": "POC1_Ia", "Pmu_ds1_poc_p": "POC1_Pmw"},
             start=0.05, step=5)
    elif name == "XFC300_OneCycle":
        save(stem, {"vdc": "ds15_xfc1A_Vlink", **{f"Bus_1502_v[{j}]": "POC15_V" + phase
                                                  for j, phase in enumerate("abc", 1)}}, stop=1 / 60)
    elif name == "XFC300_AB":
        data["v"] = np.linalg.norm([data["POC15_V" + phase] for phase in "abc"], axis=0)
        data["i"] = np.linalg.norm([data["POC15_I" + phase] for phase in "abc"], axis=0) / np.sqrt(3)
        save("XFC300.LineToLineFault", {"v": "v", "i": "i", "vdc": "ds15_xfc1A_Vlink"})
    elif name.startswith("XFC300_"):
        save(stem, {"vdc": "ds15_xfc1A_Vlink", "DcDc_ds15_xfc1A_dc_i": "ds15_xfc1A_ILow",
                    "vdc1": "ds1_xfc1A_Vlink", "DcDc_ds1_xfc1A_dc_i": "ds1_xfc1A_ILow"}, start=0.05, width=0.001)
    else:
        raise ValueError(f"Unknown PSCAD project {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, help="Directory containing <project>/<project>.csv")
    args = parser.parse_args()
    for project in sorted(Path(__file__).parent.glob("*/reference/*.pscx")):
        print(project.stem)
        export(project, args.runs)
