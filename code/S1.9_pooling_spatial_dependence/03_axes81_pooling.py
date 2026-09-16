"""
Axes81, Section 2: pooled and regional random-effects estimation of the
per-site trend in M, A1, and phase shift (days), reusing the validated
dersimonian_laird estimator (Task E4 / Check 2c) unmodified.

Per-site effect sizes pooled:
  - M, A1: the Theil-Sen slope (degC/yr) from Section 1b, full record
    primary, 1982-2006 reported alongside for the consistency check 0b
    asks for. Per-site variance for pooling is derived from the
    bootstrap slope CI half-width ((ci_hi-ci_lo)/(2*1.96))^2 -- the
    standard way to feed a bootstrap-CI'd effect into a variance-weighted
    meta-analysis when the CI itself, not a parametric SE, is what was
    computed.
  - phase: the first/last-15-year circular-mean shift in DAYS (Section
    1b's block-bootstrap statistic) -- not the circular-linear r_cl,
    which is a correlation coefficient, not a days-per-year rate, and
    would not pool interpretably. Same CI-half-width-to-variance
    conversion.

Region-clustered inference (0c): region-level random-effects pooling
(2b) IS the region-clustered inference for the regional breakdown;
Check 1's <30-cluster caveat (11 regions) applies throughout.

Reads extension/axes81/tables/axes81_1b_trends.csv,
extension/axes81/tables/axes81_1b_phase_block_shift.csv.
Writes extension/axes81/tables/axes81_2a_pooled.csv,
extension/axes81/tables/axes81_2b_regional.csv,
extension/axes81/tables/axes81_2c_detection_counts.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "extension" / "scripts"))
import importlib.util
spec_e4 = importlib.util.spec_from_file_location("e4", ROOT / "extension" / "scripts" / "16_taskE4_distributional_analysis.py")
e4 = importlib.util.module_from_spec(spec_e4)
spec_e4.loader.exec_module(e4)

OUT = ROOT / "extension" / "axes81" / "tables"


def ci_to_var(ci_lo, ci_hi):
    return ((ci_hi - ci_lo) / (2 * 1.959963985)) ** 2


def pool(effect, var, label):
    valid = np.isfinite(effect) & np.isfinite(var) & (var > 0)
    if valid.sum() < 3:
        return dict(label=label, n_sites=int(valid.sum()), pooled=np.nan, ci_lo=np.nan, ci_hi=np.nan, tau2=np.nan, I2=np.nan)
    res = e4.dersimonian_laird(effect[valid], var[valid])
    return dict(label=label, n_sites=int(valid.sum()), pooled=res["pooled"], ci_lo=res["ci"][0], ci_hi=res["ci"][1],
                tau2=res["tau2"], I2=res["I2"])


def main():
    trends = pd.read_csv(OUT / "axes81_1b_trends.csv")
    blocks = pd.read_csv(OUT / "axes81_1b_phase_block_shift.csv")

    # ---- assemble per-site effect+variance for each axis x period ----
    frames = []
    for axis in ["M", "A1"]:
        for period in ["full", "pre2007"]:
            sub = trends[(trends.axis == axis) & (trends.period == period)].copy()
            sub["effect"] = sub["slope"]
            sub["var"] = ci_to_var(sub["slope_ci_lo"], sub["slope_ci_hi"])
            sub["axis_label"] = f"{axis}_{period}"
            frames.append(sub[["site_id", "region", "axis_label", "effect", "var", "p_raw", "p_fdr", "fdr_significant"]])
    for period in ["full", "pre2007"]:
        sub = blocks[blocks.period == period].copy()
        sub["effect"] = sub["shift_days"]
        sub["var"] = ci_to_var(sub["shift_ci_lo"], sub["shift_ci_hi"])
        sub["axis_label"] = f"phase_shift_days_{period}"
        # attach phase permutation p/fdr from trends table (axis=='phase') for detection-count purposes
        pp = trends[(trends.axis == "phase") & (trends.period == period)][["site_id", "p_raw", "p_fdr", "fdr_significant"]]
        sub = sub.merge(pp, on="site_id", how="left")
        frames.append(sub[["site_id", "region", "axis_label", "effect", "var", "p_raw", "p_fdr", "fdr_significant"]])
    all_df = pd.concat(frames, ignore_index=True)
    all_df.to_csv(OUT / "axes81_2_effect_table.csv", index=False)

    # ---- 2a: pooled, all 81 sites ----
    print("=== 2a: pooled random-effects, all sites ===")
    pooled_rows = []
    for label, g in all_df.groupby("axis_label"):
        res = pool(g["effect"].to_numpy(), g["var"].to_numpy(), label)
        pooled_rows.append(res)
        print(f"  {label:26s} n={res['n_sites']:2d} pooled={res['pooled']:+.5f} "
              f"CI=[{res['ci_lo']:+.5f},{res['ci_hi']:+.5f}] tau2={res['tau2']:.6f} I2={res['I2']:.1f}%")
    pd.DataFrame(pooled_rows).to_csv(OUT / "axes81_2a_pooled.csv", index=False)

    # ---- 2b: by region ----
    print("\n=== 2b: pooled random-effects, by region ===")
    region_rows = []
    for label, g in all_df.groupby("axis_label"):
        for region, gr in g.groupby("region"):
            res = pool(gr["effect"].to_numpy(), gr["var"].to_numpy(), f"{label}__{region}")
            res["axis_label"] = label
            res["region"] = region
            region_rows.append(res)
    region_df = pd.DataFrame(region_rows)
    region_df.to_csv(OUT / "axes81_2b_regional.csv", index=False)
    for label in all_df.axis_label.unique():
        sub = region_df[region_df.axis_label == label].sort_values("pooled", ascending=False)
        excl_zero = sub[(sub.ci_lo > 0) | (sub.ci_hi < 0)]
        print(f"  {label}: {len(excl_zero)}/{len(sub)} regions exclude zero -> "
              f"{excl_zero.region.tolist()}")

    # ---- 2c: detection counts (secondary) ----
    print("\n=== 2c: detection counts after FDR (secondary to pooled estimates) ===")
    count_rows = []
    for label, g in all_df.groupby("axis_label"):
        n_sig = int(g["fdr_significant"].sum())
        n_total = int(g["fdr_significant"].notna().sum())
        count_rows.append(dict(axis_label=label, n_significant_fdr=n_sig, n_total=n_total))
        print(f"  {label:26s} {n_sig}/{n_total} significant after FDR")
    pd.DataFrame(count_rows).to_csv(OUT / "axes81_2c_detection_counts.csv", index=False)

    print("\nWrote all Section 2 tables to", OUT)


if __name__ == "__main__":
    main()
