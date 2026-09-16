"""
Extension Task A, item 4: formal changepoint detection on the ANNUAL
lag1_ac series (not "largest jump in a 5-year bin", which is partly a
binning artefact -- an annual series with a proper changepoint algorithm
is not). Uses `ruptures` (installed for this purpose; not previously a
dependency of this project) with binary segmentation, L2 cost, forced to
one breakpoint per site (n_bkps=1) -- the question asked is "is there A
common date," which is exactly what a single forced breakpoint answers;
multiple-breakpoint model selection was not requested and is not needed
to answer that question.

Validation: before trusting `ruptures.Binseg` on real data, it is run on
a synthetic step series with a KNOWN true changepoint location (mirroring
the "validate any new estimator" rule used throughout the audit/extension)
to confirm it recovers the known break point exactly under a clean signal,
and recovers it approximately under added noise matching the real series'
observed residual scale.

Changepoint YEAR confidence interval: parametric residual bootstrap --
fit the two-segment step model at the detected breakpoint, resample its
residuals (case resampling, n_boot=2000, seed fixed), rerun the SAME
Binseg(n_bkps=1) on each resampled series, take the 5th/95th percentile
of the resulting breakpoint-year distribution as a 90% CI (using 90% not
95% given n=44 datapoints is not large for tail percentiles of a discrete
location estimate; stated explicitly, not hidden as a "95%" label it
doesn't really support at this n).

Run on: OISST annual lag1_ac (9 sites), CoralTemp annual lag1_ac (2 dual-
product sites), NDBC SMKF1 annual lag1_ac (in-situ).

Reads extension/tables/taskA_annual_lag1ac.csv,
extension/tables/taskA_ndbc_smkf1_annual_lag1ac.csv.
Writes extension/tables/taskA_changepoints.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ruptures as rpt

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "extension" / "tables"

N_BOOT = 2000
SEED = 20260901


def validate_on_synthetic():
    print("=== Validating ruptures.Binseg(n_bkps=1) on synthetic step series ===")
    rng = np.random.default_rng(1)
    n = 44
    true_break_idx = 25  # index 25 -> the break is BETWEEN index 24 and 25
    level1, level2 = 0.85, 0.92
    results = []
    for noise_sd in [0.0, 0.01, 0.02, 0.04]:
        hits = []
        for rep in range(50):
            rng_r = np.random.default_rng(1000 + rep)
            series = np.concatenate([
                np.full(true_break_idx, level1), np.full(n - true_break_idx, level2)
            ]) + rng_r.normal(0, noise_sd, n)
            algo = rpt.Binseg(model="l2").fit(series.reshape(-1, 1))
            bkps = algo.predict(n_bkps=1)
            detected_idx = bkps[0]  # ruptures reports the END of the first segment (exclusive)
            hits.append(detected_idx)
        hits = np.array(hits)
        exact = np.mean(hits == true_break_idx)
        within1 = np.mean(np.abs(hits - true_break_idx) <= 1)
        print(f"  noise_sd={noise_sd}: true_break_idx={true_break_idx}, "
              f"exact recovery={exact:.2f}, within +/-1={within1:.2f}, mean detected idx={hits.mean():.2f}")
        results.append(dict(noise_sd=noise_sd, exact_recovery=exact, within_1_recovery=within1))
    return pd.DataFrame(results)


def detect_changepoint(series_years, series_vals, n_boot=N_BOOT, seed=SEED):
    n = len(series_vals)
    if n < 10:
        return dict(changepoint_year=np.nan, ci_lo=np.nan, ci_hi=np.nan, n_years=n, note="too few years")
    algo = rpt.Binseg(model="l2").fit(series_vals.reshape(-1, 1))
    bkps = algo.predict(n_bkps=1)
    idx = bkps[0]
    # idx is the index of the START of the second segment (0-indexed into series_vals)
    cp_year = series_years[idx] if idx < n else series_years[-1]
    seg1_mean, seg2_mean = series_vals[:idx].mean(), series_vals[idx:].mean()
    fitted = np.concatenate([np.full(idx, seg1_mean), np.full(n - idx, seg2_mean)])
    residuals = series_vals - fitted

    rng = np.random.default_rng(seed)
    boot_years = []
    for i in range(n_boot):
        boot_resid = rng.choice(residuals, size=n, replace=True)
        boot_series = fitted + boot_resid
        algo_b = rpt.Binseg(model="l2").fit(boot_series.reshape(-1, 1))
        bkps_b = algo_b.predict(n_bkps=1)
        idx_b = bkps_b[0]
        boot_years.append(series_years[idx_b] if idx_b < n else series_years[-1])
    boot_years = np.array(boot_years)
    lo, hi = np.percentile(boot_years, [5, 95])
    return dict(changepoint_year=cp_year, ci_lo=lo, ci_hi=hi, n_years=n,
                seg1_mean=seg1_mean, seg2_mean=seg2_mean, note="")


def main():
    valid_df = validate_on_synthetic()
    valid_df.to_csv(TAB / "taskA_changepoint_synthetic_validation.csv", index=False)
    print("\nWrote", TAB / "taskA_changepoint_synthetic_validation.csv")

    print("\n=== Detecting changepoints on real annual lag1_ac series ===")
    rows = []

    annual = pd.read_csv(TAB / "taskA_annual_lag1ac.csv")
    for (site, product), g in annual.groupby(["site", "product"]):
        g = g.sort_values("year")
        years, vals = g["year"].to_numpy(), g["lag1_ac"].to_numpy()
        res = detect_changepoint(years, vals)
        res.update(site=site, source=product)
        rows.append(res)
        print(f"{product}/{site}: changepoint={res['changepoint_year']} "
              f"[{res['ci_lo']:.0f},{res['ci_hi']:.0f}]  seg1_mean={res.get('seg1_mean', np.nan):.4f} "
              f"seg2_mean={res.get('seg2_mean', np.nan):.4f}")

    for station_file, station_label in [("taskA_ndbc_smkf1_annual_lag1ac.csv", "NDBC_SMKF1"),
                                          ("taskA_ndbc_kywf1_annual_lag1ac.csv", "NDBC_KYWF1")]:
        ndbc_path = TAB / station_file
        if ndbc_path.exists():
            ndbc = pd.read_csv(ndbc_path).sort_values("year")
            years, vals = ndbc["year"].to_numpy(), ndbc["lag1_ac"].to_numpy()
            res = detect_changepoint(years, vals)
            res.update(site="FL_Keys_area", source=station_label)
            rows.append(res)
            print(f"{station_label}: changepoint={res['changepoint_year']} "
                  f"[{res['ci_lo']:.0f},{res['ci_hi']:.0f}]  "
                  f"seg1_mean={res.get('seg1_mean', np.nan):.4f} seg2_mean={res.get('seg2_mean', np.nan):.4f} "
                  f"n_years={res['n_years']}")
        else:
            print(f"{station_label} annual series not found ({ndbc_path}) -- skipping")

    out = pd.DataFrame(rows)
    out.to_csv(TAB / "taskA_changepoints.csv", index=False)
    print("\nWrote", TAB / "taskA_changepoints.csv")

    oisst_cps = out[out.source == "OISST_v2.1"]["changepoint_year"].dropna()
    print(f"\nOISST changepoint years across 9 sites: {sorted(oisst_cps.tolist())}")
    print(f"Median: {oisst_cps.median()}, range: {oisst_cps.min()}-{oisst_cps.max()}")


if __name__ == "__main__":
    main()
