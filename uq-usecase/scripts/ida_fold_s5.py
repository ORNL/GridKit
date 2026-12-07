"""Fold test on scoping5 IDACalcIC failures at datacenter buses 108 and 120 (item 5).

    python ida_fold_s5.py [--n-disp 30] [--n-ctrl 4] [--jobs 16] [--seed 1]
                          [--buses 108,120] [--out fold_s5.csv]

For a seeded sample of dispatches with IDACalcIC failures at dc_bus 108 or 120,
runs the fixed-state continuation (ida_fixed_state_test.continuation) at every
IDACalcIC fault bus of the dispatch and at up to n_ctrl sim-ok fault buses of the
same dispatch. Each dispatch uses its own case.json, dc_alpha_p and datacenter
loads (the module's DC_ALPHA is set per dispatch).

H1 predicts: IDACalcIC <=> no fault-on solution on the pre-fault branch (reached=False).
Pre-fault residual (f0) is recorded to check the Python network matches the sim case.

Also tabulates inertia_MWs by n_commit for dispatches with and without any
IDACalcIC at each dc bus. Inertia is per dispatch, so the comparison is across
dispatches, not within one.

Outputs in /scratch/isatkaus/gridkit-analysis/ida_fold_s5/: fold_s5.csv, inertia_by_ncommit.csv
"""

import argparse
import collections
import csv
import json
import random
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import failure_audit as fa  # noqa: E402
import ida_fixed_state_test as t  # noqa: E402

CAMPAIGN = "scoping5_ap08_qlim"
SCRATCH = fa.SCRATCH / CAMPAIGN
OUT = Path("/scratch/isatkaus/gridkit-analysis/ida_fold_s5")
FAILED = ("solve_failed", "sim_failed")


def job(args):
    disp, fdir, fault_bus, alpha, role, status = args
    t.DC_ALPHA = alpha
    case = json.loads((SCRATCH / disp / fdir / "case.json").read_text())
    net = t.Net(case, dc_on=True)
    net.set_fault_bus(net.num.index(fault_bus))
    f0 = float(np.max(np.abs(net.F(net.V0, 0.0))))
    s, _, nsteps = t.continuation(net)
    reached = s >= 1.0 - 1e-12
    return {
        "dispatch": disp,
        "fault_dir": fdir,
        "fault_bus": fault_bus,
        "role": role,
        "ida_status": status,
        "dc_alpha_p": alpha,
        "dc_in_case": net.dc_idx is not None,
        "f0_prefault": f"{f0:.3e}",
        "reached": reached,
        "s_max": round(s, 6),
        "x_crit": "" if reached else round(net.X / s, 6),
        "nsteps": nsteps,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-disp", type=int, default=30)
    ap.add_argument("--n-ctrl", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--buses", default="108,120")
    ap.add_argument("--out", default="fold_s5.csv")
    a = ap.parse_args()
    buses = tuple(int(x) for x in a.buses.split(","))
    OUT.mkdir(parents=True, exist_ok=True)

    rows = fa.load(CAMPAIGN)
    print("status counts:", dict(collections.Counter(r["status"] for r in rows.values())))

    by_disp = collections.defaultdict(list)
    for tag, r in rows.items():
        by_disp[tag.split("__")[0]].append(tag)

    ic = collections.defaultdict(list)  # dispatch -> IDACalcIC tags
    for tag, r in rows.items():
        if r["status"] == "sim_failed" and r["dc_bus"] in buses:
            if fa.sim_kind(CAMPAIGN, tag)[0] == "IDACalcIC":
                ic[tag.split("__")[0]].append(tag)

    rng = random.Random(a.seed)
    jobs = []
    for dcb in buses:
        disps = sorted(d for d in ic if rows[ic[d][0]]["dc_bus"] == dcb)
        chosen = rng.sample(disps, min(a.n_disp, len(disps)))
        print(f"dc_bus {dcb}: {len(disps)} dispatches with IDACalcIC; sampling {len(chosen)}")
        for d in chosen:
            alpha = rows[ic[d][0]]["dc_alpha_p"]
            for tag in ic[d]:
                r = rows[tag]
                jobs.append((d, tag.split("__")[1], r["fault_bus"], alpha, "ic", "IDACalcIC"))
            ctrl = [g for g in by_disp[d] if g not in ic[d] and rows[g]["status"] not in FAILED]
            for tag in rng.sample(ctrl, min(a.n_ctrl, len(ctrl))):
                r = rows[tag]
                jobs.append((d, tag.split("__")[1], r["fault_bus"], alpha, "control", r["status"]))
    print(f"{len(jobs)} continuations")

    fields = ["dispatch", "fault_dir", "fault_bus", "role", "ida_status", "dc_alpha_p",
              "dc_in_case", "f0_prefault", "reached", "s_max", "x_crit", "nsteps"]
    results = []
    with (OUT / a.out).open("w", newline="") as f, Pool(a.jobs) as pool:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for res in pool.imap_unordered(job, jobs):
            results.append(res)
            w.writerow(res)
            f.flush()

    print("\nfold test (reached = fault-on solution exists on pre-fault branch)")
    cross = collections.Counter((x["role"], x["reached"]) for x in results)
    for k in sorted(cross):
        print(f"  role={k[0]:<8} reached={str(k[1]):<5} count={cross[k]}")
    ic_res = [x for x in results if x["role"] == "ic"]
    n_fold = sum(not x["reached"] for x in ic_res)
    print(f"  IDACalcIC rows that are folds: {n_fold} of {len(ic_res)}")
    print(f"  dc_in_case all true: {all(x['dc_in_case'] for x in results)}")
    f0s = [float(x["f0_prefault"]) for x in results]
    print(f"  pre-fault |F| max: {max(f0s):.3e}")

    # Inertia by n_commit: dispatches with any IDACalcIC at dc bus vs without.
    inertia_rows = []
    print("\ninertia_MWs by n_commit (dispatch level)")
    for dcb in buses:
        groups = collections.defaultdict(lambda: {"ic": [], "no": []})
        for d, tags in by_disp.items():
            r0 = rows[tags[0]]
            if r0["dc_bus"] != dcb:
                continue
            if all(rows[g]["status"] == "solve_failed" for g in tags):
                continue
            key = "ic" if d in ic else "no"
            groups[r0["n_commit"]][key].append(r0["inertia_MWs"])
        for nc in sorted(groups):
            g = groups[nc]
            m_ic = np.mean(g["ic"]) if g["ic"] else float("nan")
            m_no = np.mean(g["no"]) if g["no"] else float("nan")
            inertia_rows.append({"dc_bus": dcb, "n_commit": nc, "n_ic": len(g["ic"]),
                                 "n_no_ic": len(g["no"]), "mean_inertia_ic": round(m_ic, 1),
                                 "mean_inertia_no_ic": round(m_no, 1)})
            print(f"  bus {dcb} n_commit {nc:>3}: IC {len(g['ic']):>4} (mean H {m_ic:9.1f}) | "
                  f"no-IC {len(g['no']):>4} (mean H {m_no:9.1f})")
    with (OUT / "inertia_by_ncommit.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(inertia_rows[0].keys()))
        w.writeheader()
        w.writerows(inertia_rows)
    print(f"\nwritten to {OUT}")


if __name__ == "__main__":
    main()
