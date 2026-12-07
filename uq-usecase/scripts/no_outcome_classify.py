"""Classify every no-outcome run in a campaign by stage and cause.

    python no_outcome_classify.py <campaign> [--out <file>]

Stage (from records/*.json):
  - ac-pf@0, dc-opf@0, dc-opf@1 for status solve_failed.
  - sim_failed, then IDACalcIC or IDASolve from the scratch sim.log.

Dispatch capacity class for each dispatch (hour, n_commit, dc_bus, dc_mw),
using the merit-order commitment (depends on n_commit only) and the net
load recorded in the run (already includes the datacenter MW):
  - under:  committed thermal PMAX < need      (not enough units)
  - over:   committed thermal PMIN > need      (too many units must-run)
  - ok:     neither bound is violated          (cause is not capacity)

Inertia check: for each sim-failed run, the inertia_MWs of the run is compared
with the median inertia of the ok runs with the same dispatch (all faults).

Dispatch capacity classes are necessary conditions only. Line limits and the
AC solution are not tested here.
"""

import argparse
import collections
import glob
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "py-utils"))
import campaign as cp  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import failure_audit as fa  # noqa: E402


def capacity_class(need, pmax_sum, pmin_sum):
    if pmax_sum < need:
        return "under"
    if pmin_sum > need:
        return "over"
    return "ok"


def main(name, out_path=None):
    cfg = cp.CampaignConfig(name=name, dc_alpha_p=0.8)
    order = cp.merit_order(cfg)
    gen = cfg.seed["gen"]
    pmax = dict(zip(cfg.gid, gen["PMAX"].astype(float)))
    pmin = dict(zip(cfg.gid, gen["PMIN"].astype(float)))
    nd = set(cfg.nd)

    # Per n_commit committed thermal PMAX and PMIN sums.
    commit = {}
    for n in range(1, len(order) + 1):
        on = set(order["gid"].iloc[:n])
        th = [g for g in cfg.gid if g in on and g not in nd]
        commit[n] = (sum(pmax[g] for g in th), sum(pmin[g] for g in th))

    recs = []
    for f in sorted(glob.glob(str(fa.STORE / name / "records" / "*.json"))):
        r = json.load(open(f))
        recs.append({
            "tag": r["tag"], "status": r["status"], "hour": r["hour"],
            "n": r["n_commit"], "dc_bus": r.get("dc_bus"), "dc_mw": r.get("dc_mw", 0.0),
            "fault": r.get("fault_bus"), "net": r.get("net_mw"),
            "stage": r.get("fail_stage"), "reason": r.get("fail_reason"),
            "inertia": r.get("inertia_MWs"),
        })

    # Dispatch-level classes (one per dispatch key).
    disp_class = {}
    disp_stage = {}
    for r in recs:
        key = (r["hour"], r["n"], r["dc_bus"], r["dc_mw"])
        if key not in disp_class:
            pmx, pmn = commit[r["n"]]
            disp_class[key] = capacity_class(r["net"], pmx, pmn)
        if r["status"] == "solve_failed":
            disp_stage[key] = r["stage"]

    # Median inertia of ok runs per dispatch.
    ok_inertia = collections.defaultdict(list)
    for r in recs:
        if r["status"] == "ok" and r["inertia"] is not None:
            ok_inertia[(r["hour"], r["n"], r["dc_bus"], r["dc_mw"])].append(r["inertia"])
    med_ok = {k: statistics.median(v) for k, v in ok_inertia.items()}

    # sim kind from logs (sim_failed runs only).
    sim_kind = {}
    for r in recs:
        if r["status"] == "sim_failed":
            sim_kind[r["tag"]] = fa.sim_kind(name, r["tag"])[0]

    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    total = collections.Counter(r["status"] for r in recs)
    out(f"== {name}: {len(recs)} runs; {dict(total)}")
    no_out = total["solve_failed"] + total["sim_failed"]
    out(f"no-outcome runs: {no_out} ({100 * no_out / len(recs):.1f} %)")

    out("\n[1] solve_failed by stage x capacity class of the dispatch")
    c = collections.Counter()
    for r in recs:
        if r["status"] == "solve_failed":
            key = (r["hour"], r["n"], r["dc_bus"], r["dc_mw"])
            c[(r["stage"], disp_class[key])] += 1
    for k, v in sorted(c.items()):
        out(f"  {k[0]:9s} {k[1]:6s} {v}")

    out("\n[2] sim_failed by kind x capacity class of the dispatch")
    c = collections.Counter()
    for r in recs:
        if r["status"] == "sim_failed":
            key = (r["hour"], r["n"], r["dc_bus"], r["dc_mw"])
            c[(sim_kind[r["tag"]], disp_class[key])] += 1
    for k, v in sorted(c.items()):
        out(f"  {k[0]:10s} {k[1]:6s} {v}")

    out("\n[3] sim_failed by kind x dc_bus (dc_mw > 0)")
    c = collections.Counter()
    for r in recs:
        if r["status"] == "sim_failed" and r["dc_mw"] > 0:
            c[(r["dc_bus"], sim_kind[r["tag"]])] += 1
    for k, v in sorted(c.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        out(f"  dc{k[0]} {k[1]} {v}")

    out("\n[4] sim_failed inertia vs median ok inertia of the same dispatch")
    rel = collections.defaultdict(list)
    for r in recs:
        if r["status"] == "sim_failed" and r["inertia"] is not None:
            key = (r["hour"], r["n"], r["dc_bus"], r["dc_mw"])
            if key in med_ok:
                rel[sim_kind[r["tag"]]].append(r["inertia"] / med_ok[key])
    for k, v in rel.items():
        v = sorted(v)
        out(f"  {k}: n={len(v)} ratio p10={v[len(v)//10]:.2f} "
            f"p50={v[len(v)//2]:.2f} p90={v[9*len(v)//10]:.2f}")

    out("\n[5] dispatches by stage and capacity class")
    c = collections.Counter()
    for key, cls in disp_class.items():
        st = disp_stage.get(key, "solved")
        c[(st, cls)] += 1
    for k, v in sorted(c.items()):
        out(f"  {k[0]:9s} {k[1]:6s} {v}")

    if out_path:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("campaign")
    ap.add_argument("--out")
    a = ap.parse_args()
    main(a.campaign, a.out)
