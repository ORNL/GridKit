"""Preliminary summary of the scoping campaigns (aleatoric3, aleatoric4).

    python scripts/scoping_summary.py [campaign ...]

Defaults to aleatoric3 and aleatoric4. Reads per-condition records, drops baseline duplicates, and prints the ok rate,
dispatch/PF and simulation failure rates, and CCT by datacenter arm, plus a one-way
eta-squared per factor on ok runs with a CCT value.
"""

import glob
import sys
from pathlib import Path

import pandas as pd

STORE = Path("/kfs2/projects/scidac/scidac-data/gridkit-campaigns")
CAMPAIGNS = sys.argv[1:] or ["aleatoric3_ap08_qlim", "aleatoric4_ap08_qlim"]
FACTORS = ["hour", "n_commit", "fault_bus", "h_scale", "arm"]
THRESH_S = 0.25


def load() -> pd.DataFrame:
    import json

    rows = []
    for c in CAMPAIGNS:
        for f in glob.glob(str(STORE / c / "records" / "*.json")):
            with open(f) as fh:
                rec = json.load(fh)
            rec["campaign"] = c
            rows.append(rec)
    df = pd.DataFrame(rows)
    # Baseline arms are repeated in both campaigns; tags are unique per condition.
    df = df.drop_duplicates("tag", keep="first").reset_index(drop=True)
    df["arm"] = [
        "baseline" if pd.isna(b) else f"bus{int(b)}_{int(m)}MW"
        for b, m in zip(df["dc_bus"], df["dc_mw"])
    ]
    df["cct"] = pd.to_numeric(df["cct_s"], errors="coerce")
    return df


def eta_squared(df: pd.DataFrame, factor: str) -> float:
    y = df["cct"]
    grand = y.mean()
    ss_tot = ((y - grand) ** 2).sum()
    ss_between = sum(
        len(g) * (g.mean() - grand) ** 2 for _, g in y.groupby(df[factor])
    )
    return float(ss_between / ss_tot) if ss_tot > 0 else float("nan")


def main() -> None:
    df = load()
    print(f"records after dedupe: {len(df)}")
    print("\nstatus counts:")
    print(df["status"].value_counts().to_string())

    df["ok"] = df["status"].eq("ok")
    arm = df.groupby("arm").agg(
        n=("tag", "size"),
        ok_rate=("ok", "mean"),
        dispatch_pf_fail=("fail_stage", lambda x: x.fillna("").str.contains("dc-opf|ac-pf").mean()),
        sim_fail=("status", lambda x: x.eq("sim_failed").mean()),
    )
    s = df[df["ok"] & df["cct"].notna()]
    arm = arm.join(
        s.groupby("arm").agg(
            n_cct=("cct", "size"),
            cct_median=("cct", "median"),
            frac_below_thresh=("cct", lambda x: (x < THRESH_S).mean()),
            frac_censored=("cct_censored", "mean"),
        )
    )
    print("\nby arm (rates over all rows; CCT stats over ok runs with a CCT value):")
    print(arm.round(3).to_string())

    print("\nmedian CCT by fault bus and arm (ok runs with a CCT value):")
    piv = s.pivot_table(index="fault_bus", columns="arm", values="cct", aggfunc="median")
    print(piv.round(3).to_string())

    print("\none-way eta-squared on ok runs with a CCT value (share of CCT variance):")
    for f in FACTORS:
        print(f"  {f:<10} {eta_squared(s, f):.3f}")


if __name__ == "__main__":
    main()
