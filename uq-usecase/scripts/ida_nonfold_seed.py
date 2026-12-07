"""Follow-up on IDACalcIC failures that are not folds (ida_fold_s5.py output).

    python ida_nonfold_seed.py [--csv <fold csv>] [--max-rows 120] [--jobs 16] [--seed 1]

The fold scan (fault-on continuation) separates two failure classes. In the wide
scan every fold row stops at t = 1.0 (fault-on) and every non-fold row stops at
t = 1.1 (fault clearing, the campaign's fault_off event). So a non-fold IDACalcIC
is a clearing-time IC failure, not a fault-on one.

For each non-fold IDACalcIC row (reached = True) this runs:

  1. the fixed-state continuation again with finer step limits (fault-on root
     exists either way: a step-size artifact check for the fault-on state).
  2. the campaign's own case.json and solver.json, unchanged (fault on at 1.0,
     off at 1.1, tmax 10), run twice: is the IDACalcIC reproducible?

The earlier seeded variant (fault-on bus voltages as the IC) and the 1.2 s event
mode were dropped: neither matches the clearing event where these fail.

Output: /scratch/isatkaus/gridkit-analysis/ida_nonfold/nonfold_seed.csv.
Run directories: /scratch/isatkaus/gridkit-campaigns/ida_zoom/nonfold/<case>__{orig,rep}/.
Run under srun on a compute node (see scripts/ida_nonfold.sh); not on the login node.
"""

import argparse
import collections
import csv
import json
import random
import shutil
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "py-utils"))
import campaign as cp  # noqa: E402
import failure_audit as fa  # noqa: E402
import ida_fixed_state_test as t  # noqa: E402
import ida_zoom as iz  # noqa: E402

CAMPAIGN = "scoping5_ap08_qlim"
SCRATCH = fa.SCRATCH / CAMPAIGN
OUT = Path("/scratch/isatkaus/gridkit-analysis/ida_nonfold")
RUNS = iz.OUT_ROOT / "nonfold"
DEFAULT_CSV = Path("/scratch/isatkaus/gridkit-analysis/ida_fold_s5/fold_s5_wide.csv")
FINE = dict(DS0=0.002, DS_MAX=0.01, DS_MIN=1e-8)


def continuation_root(case, fault_bus, alpha, fine=False):
    t.DC_ALPHA = alpha
    net = t.Net(case, dc_on=True)
    net.set_fault_bus(net.num.index(fault_bus))
    saved = (t.DS0, t.DS_MAX, t.DS_MIN)
    if fine:
        t.DS0, t.DS_MAX, t.DS_MIN = FINE["DS0"], FINE["DS_MAX"], FINE["DS_MIN"]
    try:
        s, V, nsteps = t.continuation(net)
    finally:
        t.DS0, t.DS_MAX, t.DS_MIN = saved
    return net, s, V, nsteps


def last_time(case_dir):
    """Last simulated t in the campaign's omega csv (where the run stopped)."""
    last = None
    with open(case_dir / "ACTIVSg200.omega.csv") as f:
        for line in f:
            last = line
    return round(float(last.split(",")[0]), 6)


def run_campaign_exact(label, case_dir):
    """Run the campaign's case.json and solver.json unchanged. Returns the status."""
    wd = RUNS / label
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True)
    shutil.copy(case_dir / "case.json", wd / "case.json")
    shutil.copy(case_dir / "solver.json", wd / "solver.json")
    r = subprocess.run([str(iz.RUNNER), "solver.json"], cwd=wd, capture_output=True,
                       text=True, env=cp.runner_env())
    log = r.stdout + r.stderr
    (wd / "sim.log").write_text(log)
    csv_ok = next(iter(wd.glob("*.csv")), None) is not None
    if r.returncode == 0 and csv_ok:
        return "ok"
    if "IDACalcIC" in log:
        return "IDACalcIC"
    if "IDASolve" in log:
        return "IDASolve"
    return "other"


def work(row):
    # CSV fields are strings; the solver and run_one need numeric types.
    disp, fdir = row["dispatch"], row["fault_dir"]
    fb, alpha = int(row["fault_bus"]), float(row["dc_alpha_p"])
    case_dir = SCRATCH / disp / fdir
    case = json.loads((case_dir / "case.json").read_text())
    _, s_def, _, _ = continuation_root(case, fb, alpha)
    _, s_fine, _, _ = continuation_root(case, fb, alpha, fine=True)

    tag = f"{disp}__{fdir}"
    return {
        "dispatch": disp,
        "fault_dir": fdir,
        "fault_bus": fb,
        "dc_alpha_p": alpha,
        "last_t_campaign": last_time(case_dir),
        "s_default": round(s_def, 6),
        "reached_default": s_def >= 1.0 - 1e-12,
        "s_fine": round(s_fine, 6),
        "reached_fine": s_fine >= 1.0 - 1e-12,
        "ida_orig": run_campaign_exact(f"{tag}__orig", case_dir),
        "ida_repeat": run_campaign_exact(f"{tag}__rep", case_dir),
        "case_dir": str(case_dir),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=str(DEFAULT_CSV))
    ap.add_argument("--max-rows", type=int, default=120)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    RUNS.mkdir(parents=True, exist_ok=True)

    with open(a.csv) as f:
        rows = list(csv.DictReader(f))
    nonfold = [r for r in rows if r["role"] == "ic" and r["reached"] == "True"]
    print(f"IDACalcIC rows: {sum(r['role'] == 'ic' for r in rows)}; non-fold: {len(nonfold)}")
    if len(nonfold) > a.max_rows:
        nonfold = random.Random(a.seed).sample(nonfold, a.max_rows)
        print(f"sampling {len(nonfold)} non-fold rows")

    fields = ["dispatch", "fault_dir", "fault_bus", "dc_alpha_p", "last_t_campaign",
              "s_default", "reached_default", "s_fine", "reached_fine", "ida_orig",
              "ida_repeat", "case_dir"]
    results = []
    with (OUT / "nonfold_seed.csv").open("w", newline="") as f, Pool(a.jobs) as pool:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for res in pool.imap_unordered(work, nonfold):
            results.append(res)
            w.writerow(res)
            f.flush()

    print("\nreproducibility and continuation check")
    print("  reached_fine all true:", all(r["reached_fine"] for r in results))
    print("  reached_default all true:", all(r["reached_default"] for r in results))
    print("  ida_orig:", dict(collections.Counter(r["ida_orig"] for r in results)))
    print("  ida_repeat:", dict(collections.Counter(r["ida_repeat"] for r in results)))
    print("  orig == repeat:", sum(r["ida_orig"] == r["ida_repeat"] for r in results), "of", len(results))
    print("  last_t_campaign:", dict(collections.Counter(r["last_t_campaign"] for r in results)))
    print(f"\nwritten to {OUT / 'nonfold_seed.csv'}")


if __name__ == "__main__":
    main()
