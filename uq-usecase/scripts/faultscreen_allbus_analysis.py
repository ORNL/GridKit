"""Summarize the all-bus base fault screen (faultscreen_allbus_base).

    python faultscreen_allbus_analysis.py

Writes TSVs to /scratch/isatkaus/gridkit-analysis/faultscreen_allbus_base/:
  records.tsv        one row per condition (hour, n_commit, fault_bus, status)
  by_bus.tsv         per fault bus: failures out of dispatches run
  by_dispatch.tsv    per dispatch: failures out of buses run
and prints the headline counts.
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, "/home/isatkaus/gridkit/uq-usecase/scripts")
import failure_audit as fa  # noqa: E402

OUT = Path("/scratch/isatkaus/gridkit-analysis/faultscreen_allbus_base")
OLD = "scoping5_ap08_qlim"
NEW = "faultscreen_allbus_base"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    recs = fa.load(NEW)
    rows = []
    for tag, r in recs.items():
        rows.append(
            {
                "tag": tag,
                "hour": r.get("hour"),
                "n_commit": r.get("n_commit"),
                "fault_bus": r.get("fault_bus"),
                "status": r.get("status"),
                "sim_errors": r.get("sim_errors"),
                "Vmin_fault": r.get("Vmin_fault"),
                "coi_max_rocof_Hz_s": r.get("coi_max_rocof_Hz_s"),
                "inertia_MWs": r.get("inertia_MWs"),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "records.tsv", sep="\t", index=False)

    df["fail"] = df["status"].ne("ok")
    df["disp"] = df["hour"].astype(str) + "_n" + df["n_commit"].astype(str)
    by_bus = (
        df.groupby("fault_bus")
        .agg(runs=("fail", "size"), fails=("fail", "sum"))
        .assign(fail_rate=lambda d: d.fails / d.runs)
        .sort_values("fails", ascending=False)
    )
    by_bus.to_csv(OUT / "by_bus.tsv", sep="\t")
    by_disp = (
        df.groupby("disp")
        .agg(runs=("fail", "size"), fails=("fail", "sum"))
        .assign(fail_rate=lambda d: d.fails / d.runs)
        .sort_values("fails", ascending=False)
    )
    by_disp.to_csv(OUT / "by_dispatch.tsv", sep="\t")

    n = len(df)
    print(f"conditions: {n}  dispatches: {df['disp'].nunique()}  buses: {df['fault_bus'].nunique()}")
    print(f"status counts:\n{df['status'].value_counts().to_string()}")
    print(f"fault buses with >=1 failure: {(by_bus.fails > 0).sum()}")
    print("top fault buses:\n" + by_bus.head(15).to_string())
    print("dispatches with >=1 failure:", (by_disp.fails > 0).sum())
    print("top dispatches:\n" + by_disp.head(10).to_string())

    # Overlap with the scoping5 base records (40 buses) as a reproducibility check.
    old = fa.load(OLD)
    old_base = {t: r for t, r in old.items() if r.get("dc_bus") is None}
    both = [t for t in df["tag"] if t in old_base]
    mism = [t for t in both if recs[t]["status"] != old_base[t]["status"]]
    print(f"overlap with {OLD} base: {len(both)} conditions, status mismatches: {len(mism)}")


if __name__ == "__main__":
    main()
