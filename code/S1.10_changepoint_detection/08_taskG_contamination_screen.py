"""
Task G1/G2: contamination screen. Runs the SAME validated changepoint
detector (extension/scripts/07_taskA_changepoint_detection.py's
detect_changepoint -- ruptures.Binseg(n_bkps=1), 2000-replicate residual
bootstrap, 90% CI -- validated there against synthetic step series,
98-100% exact recovery) on every other metric's annual (or, where the
pipeline itself only defines the metric on a moving window, the SAME
moving-window series already computed elsewhere, reused as-is rather than
inventing a new "annual" definition that would need its own validation).

Per-metric construction, and why:
  - M, A1: directly from harmonic_fits.csv, genuinely one value per
    calendar year -- no construction choice needed.
  - phase: NOT run as phase_doy directly (circular quantity, a changepoint
    algorithm assumes a linear/Euclidean cost and would be misled by
    wraparound). Run on phase_sin and phase_cos separately (both linear,
    bounded [-1,1]) and both reported, per the pre-registered plan.
  - annual residual variance: np.var() of that year's harmonic-fit
    residuals from harmonic_residuals.csv -- a direct, first-order check
    on whether daily variance itself steps (distinct from lag1_ac, which
    is about correlation structure, not variance magnitude). Plain
    np.var() needs no separate validation (not a new algorithm).
  - Colwell P (3 bin widths): the pipeline has NO per-year Colwell P --
    only the moving 15-year-window series (colwell.csv). Rather than
    invent a new "annual Colwell P" (a poorly-defined quantity: a single
    year gives only 12 monthly values, not enough for a stable state x
    month contingency table, and would BE a new, unvalidated estimator),
    the EXISTING moving-window series is reused as-is, indexed by
    window_center. This directly tests whether the metric AS THE PIPELINE
    ACTUALLY COMPUTES IT is contaminated, at the cost of the same
    overlapping-window dependency Task 3 already flagged -- any
    changepoint found here carries that caveat explicitly, not silently.
  - rho_magnitude: same reasoning and same caveat -- reuses the existing
    default-offset/width moving-window series from cue_reliability.csv.

Reads audit/processed_corrected/{harmonic_fits,harmonic_residuals,colwell,
cue_reliability}.csv. Writes extension/tables/taskG_contamination_screen.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ruptures as rpt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.circular import doy_to_angle  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
TAB = ROOT / "extension" / "tables"

N_BOOT = 2000
SEED = 20260901


def detect_changepoint(series_years, series_vals, n_boot=N_BOOT, seed=SEED):
    mask = np.isfinite(series_vals)
    series_years, series_vals = np.asarray(series_years)[mask], np.asarray(series_vals)[mask]
    n = len(series_vals)
    if n < 10:
        return dict(changepoint_year=np.nan, ci_lo=np.nan, ci_hi=np.nan, n_years=n,
                     seg1_mean=np.nan, seg2_mean=np.nan, note="too few years")
    algo = rpt.Binseg(model="l2").fit(series_vals.reshape(-1, 1))
    bkps = algo.predict(n_bkps=1)
    idx = bkps[0]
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
        idx_b = algo_b.predict(n_bkps=1)[0]
        boot_years.append(series_years[idx_b] if idx_b < n else series_years[-1])
    boot_years = np.array(boot_years)
    lo, hi = np.percentile(boot_years, [5, 95])
    return dict(changepoint_year=cp_year, ci_lo=lo, ci_hi=hi, n_years=n,
                seg1_mean=seg1_mean, seg2_mean=seg2_mean, note="")


def main():
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    fits_ok = fits[(fits["product"] == "OISST_v2.1") & (fits["extraction"] == "single_pixel") &
                    (~fits["excluded_low_coverage"])]
    resid = pd.read_csv(PROC / "harmonic_residuals.csv", parse_dates=["date"])
    resid_ok = resid[(resid["product"] == "OISST_v2.1") & (resid["extraction"] == "single_pixel")]
    colwell = pd.read_csv(PROC / "colwell.csv")
    colwell_det = colwell[colwell["series"] == "detrended"]
    cue = pd.read_csv(PROC / "cue_reliability.csv")
    cue_def = cue[(cue.get("is_default", True) == True) & cue["rho_magnitude"].notna()] if "rho_magnitude" in cue.columns else cue

    rows = []

    print("=== M, A1 (genuine annual series) ===")
    for site, g in fits_ok.groupby("site"):
        g = g.sort_values("year")
        for metric in ["M", "A1"]:
            res = detect_changepoint(g["year"].to_numpy(), g[metric].to_numpy())
            res.update(metric=metric, site=site, construction="annual")
            rows.append(res)
            print(f"{metric}/{site}: cp={res['changepoint_year']} [{res['ci_lo']:.0f},{res['ci_hi']:.0f}] "
                  f"seg1={res['seg1_mean']:.3f} seg2={res['seg2_mean']:.3f}")

    print("\n=== phase (sin, cos components, genuine annual series) ===")
    for site, g in fits_ok.groupby("site"):
        g = g.sort_values("year").dropna(subset=["phase_doy"])
        ang = doy_to_angle(g["phase_doy"].to_numpy(), g["year"].to_numpy())
        for comp_name, comp_vals in [("phase_sin", np.sin(ang)), ("phase_cos", np.cos(ang))]:
            res = detect_changepoint(g["year"].to_numpy(), comp_vals)
            res.update(metric=comp_name, site=site, construction="annual")
            rows.append(res)
            print(f"{comp_name}/{site}: cp={res['changepoint_year']} [{res['ci_lo']:.0f},{res['ci_hi']:.0f}]")

    print("\n=== annual residual variance (genuine annual series) ===")
    for site, g in resid_ok.groupby("site"):
        g = g.copy()
        g["year"] = pd.DatetimeIndex(g["date"]).year
        yearly_var = g.groupby("year")["resid"].var()
        res = detect_changepoint(yearly_var.index.to_numpy(), yearly_var.to_numpy())
        res.update(metric="residual_variance", site=site, construction="annual")
        rows.append(res)
        print(f"residual_variance/{site}: cp={res['changepoint_year']} [{res['ci_lo']:.0f},{res['ci_hi']:.0f}] "
              f"seg1={res['seg1_mean']:.4f} seg2={res['seg2_mean']:.4f}")

    print("\n=== Colwell P, 3 bin widths (REUSED moving-window series, overlapping-window caveat applies) ===")
    for (site, bw), g in colwell_det.groupby(["site", "bin_width"]):
        g = g.sort_values("window_center")
        res = detect_changepoint(g["window_center"].to_numpy(), g["P"].to_numpy())
        res.update(metric=f"colwell_P_bin{bw}", site=site, construction="moving_window_15yr_REUSED")
        rows.append(res)
        print(f"colwell_P_bin{bw}/{site}: cp={res['changepoint_year']} [{res['ci_lo']:.0f},{res['ci_hi']:.0f}]")

    print("\n=== rho_magnitude (REUSED moving-window series, overlapping-window caveat applies) ===")
    for site, g in cue_def.groupby("site"):
        g = g.sort_values("window_center")
        res = detect_changepoint(g["window_center"].to_numpy(), g["rho_magnitude"].to_numpy())
        res.update(metric="rho_magnitude", site=site, construction="moving_window_15yr_REUSED")
        rows.append(res)
        print(f"rho_magnitude/{site}: cp={res['changepoint_year']} [{res['ci_lo']:.0f},{res['ci_hi']:.0f}]")

    out = pd.DataFrame(rows)
    out.to_csv(TAB / "taskG_contamination_screen.csv", index=False)
    print("\nWrote", TAB / "taskG_contamination_screen.csv")

    print("\n=== Clustering summary: how many site-metric combos cluster at 2007 or 2022? ===")
    for metric in out.metric.unique():
        sub = out[out.metric == metric]
        n_2007 = (sub.changepoint_year == 2007).sum()
        n_2022 = (sub.changepoint_year == 2022).sum()
        print(f"{metric}: {n_2007}/{len(sub)} at 2007, {n_2022}/{len(sub)} at 2022 (n={len(sub)} sites)")


if __name__ == "__main__":
    main()
