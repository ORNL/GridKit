"""Band test: does any commitment in the feasible band pass dispatch at bus 6?

    python bus6_band_test.py [--hours 8]

For sampled scoping5 hours whose bus-6 dispatch failed at DC OPF, solves every
committed-unit count in the band (bounds from `commitment_band` at net load plus
the datacenter) at bus 6 for 50-200 MW, and bus 148 at 200 MW as a control.
Writes nothing to the campaign store; cases go to scratch `band_test_bus6/`.
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, "/home/isatkaus/gridkit/uq-usecase/py-utils")
sys.path.insert(0, "/home/isatkaus/gridkit/uq-usecase/scripts")
import campaign as cp  # noqa: E402
from sweep_worker import profiles  # noqa: E402

SRC = Path("/scratch/isatkaus/gridkit-campaigns/scoping5_ap08_qlim")
SCRATCH = Path("/scratch/isatkaus/gridkit-campaigns/band_test_bus6")
OUT = SCRATCH / "results.csv"
MWS = [50.0, 100.0, 150.0, 200.0]
CONTROL = (148, 200.0)


def bus6_failing_hours() -> list[int]:
    hours = set()
    for p in SRC.glob("h*_n*_dc6-*/fail_dc-opf_0.log"):
        hours.add(int(re.match(r"h(\d+)_", p.parent.name).group(1)))
    return sorted(hours)


def pick_hours(hours: list[int], k: int) -> list[int]:
    if k >= len(hours):
        return hours
    idx = [round(i * (len(hours) - 1) / (k - 1)) for i in range(k)]
    return [hours[i] for i in idx]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--hours", type=int, default=8)
    args = p.parse_args()

    cfg = cp.CampaignConfig(name="band_test_bus6", dc_alpha_p=0.8, enforce_q_lims=True)
    at = profiles(cfg)
    order = cp.merit_order(cfg)
    hours = pick_hours(bus6_failing_hours(), args.hours)
    print(f"hours: {hours}", flush=True)

    specs, meta = [], []
    for h in hours:
        demand, wind = at(h)
        net = sum(demand.values()) - sum(wind.values())
        cases = [(6, mw) for mw in MWS] + [CONTROL]
        for bus, mw in cases:
            lo, hi = cp.commitment_band(cfg, net + mw, order)
            if lo is None:
                print(f"h{h} dc{bus}-{mw:g}: empty band at net {net + mw:.1f} MW", flush=True)
                continue
            for n in range(lo, hi + 1):
                specs.append(
                    {
                        "demand": demand,
                        "wind": wind,
                        "n_commit": n,
                        "workdir": SCRATCH / f"h{h}_n{n}_dc{bus}-{mw:g}",
                        "dc_bus": bus,
                        "dc_mw": mw,
                    }
                )
                meta.append({"hour": h, "net_base_mw": round(net, 1), "dc_bus": bus,
                             "dc_mw": mw, "n_commit": n, "band_lo": lo, "band_hi": hi})

    print(f"solving {len(specs)} dispatches", flush=True)
    out = cp.solve_points_batch(cfg, specs)

    rows = []
    for m, (case, rec) in zip(meta, out):
        m["pass"] = case is not None
        m["fail_stage"] = "" if case is not None else rec.get("fail_stage", "")
        m["fail_reason"] = "" if case is not None else str(rec.get("fail_reason", ""))[:80]
        rows.append(m)
    df = pd.DataFrame(rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)

    summ = (
        df.groupby(["hour", "net_base_mw", "dc_bus", "dc_mw"])
        .agg(band_lo=("band_lo", "first"), band_hi=("band_hi", "first"),
             n_tested=("n_commit", "size"), n_pass=("pass", "sum"))
        .reset_index()
    )
    print(summ.to_string(index=False), flush=True)
    print("\nfail stage counts (all tested):")
    print(df.loc[~df["pass"], "fail_stage"].value_counts().to_string(), flush=True)
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
