"""Base-case (no datacenter) fault screen on every bus, on the scoping5 base dispatches.

    python faultscreen_allbus_base.py --name faultscreen_allbus_base

Dispatches are the (hour, n_commit) base points of scoping5_ap08_qlim. Writes
conditions.csv and meta.json to the campaign store; run sweep_worker.py on it.
"""

import argparse
import json
import subprocess
import sys

import pandas as pd

sys.path.insert(0, "/home/isatkaus/gridkit/uq-usecase/py-utils")
sys.path.insert(0, "/home/isatkaus/gridkit/uq-usecase/scripts")
import campaign as cp  # noqa: E402
import failure_audit as fa  # noqa: E402

REPO = "/home/isatkaus/gridkit/uq-usecase"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", default="faultscreen_allbus_base")
    args = p.parse_args()

    cfg = cp.CampaignConfig(name=args.name, dc_alpha_p=0.8, enforce_q_lims=True)
    base = [r for r in fa.load("scoping5_ap08_qlim").values() if r.get("dc_bus") is None]
    pts = (
        pd.DataFrame([{"hour": r["hour"], "n_commit": r["n_commit"], "bin": r["bin"]} for r in base])
        .drop_duplicates(["hour", "n_commit"])
        .sort_values(["hour", "n_commit"])
    )
    buses = sorted(int(b) for b in cfg.seed["bus"].BUS_I)

    rows = []
    for pt in pts.itertuples():
        op = cp.OperatingPoint(hour=int(pt.hour), n_commit=int(pt.n_commit))
        for b in buses:
            d = cp.Disturbance(fault_bus=b, duration=0.1, h_scale=1.0)
            rows.append(
                {
                    "tag": f"{op.tag}__{d.tag}",
                    "bin": pt.bin,
                    "hour": int(pt.hour),
                    "n_commit": int(pt.n_commit),
                    "dc_bus": None,
                    "dc_mw": 0.0,
                    "fault_bus": b,
                    "duration": 0.1,
                    "h_scale": 1.0,
                }
            )
    C = pd.DataFrame(rows)
    C.insert(0, "idx", C.index)
    C.to_csv(cfg.store / "conditions.csv", index=False)

    sha = subprocess.run(
        ["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    (cfg.store / "meta.json").write_text(
        json.dumps(
            {
                "name": args.name,
                "git_sha": sha,
                "n_conditions": len(C),
                "n_points": len(pts),
                "n_buses": len(buses),
                "dispatches_from": "scoping5_ap08_qlim base records (dc_bus None)",
                "dc_alpha_p": 0.8,
                "enforce_q_lims": True,
                "duration": 0.1,
                "h_scale": 1.0,
                "scratch": str(cfg.scratch),
                "store": str(cfg.store),
            },
            indent=1,
        )
    )
    print(f"{len(C)} conditions: {len(pts)} dispatches x {len(buses)} buses -> {cfg.store}/conditions.csv")


if __name__ == "__main__":
    main()
