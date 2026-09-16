"""
Trend detection (task 3.4) applied to every metric series produced so far,
plus FDR control (Benjamini-Hochberg) across the full family of tests.

Family of trend tests (logged explicitly, per decisions.md):
  - M (annual mean), per site                              -> 9 tests
  - A1 (annual amplitude), per site                         -> 9 tests
  - Colwell P, per site x bin width (0.5,1.0,2.0), detrended-series windows -> 9*3=27 tests
  - lag-1 AC, per site (windowed)                            -> 9 tests
  - spectral beta, per site (windowed, only where beta_reliable)
  - rho_magnitude, per site (windowed, default offset/width)  -> 9 tests
  - phase (circular-linear correlation of phase vs. year, permutation
    p-value), per site                                       -> 9 tests
  Phase uses the circular-linear permutation test
  (lib.circular.circular_linear_trend_test, run in 07_phase_circular.py)
  rather than Theil-Sen/Mann-Kendall, since phase is a circular quantity;
  its permutation p-value is folded into the SAME Benjamini-Hochberg FDR
  pool as every other trend test here, because the FDR family should span
  all site x metric trend tests, circular or linear, not just the linear
  ones. For phase, "slope" below holds the circular-linear correlation
  coefficient r (not a rate in days/year) and p_raw == p_corrected (a
  single permutation p-value, no separate autocorrelation-correction step
  applies to a permutation test the way it does to Mann-Kendall).
Each windowed metric (Colwell P, lag1 AC, beta, rho) is trend-tested on its
moving-window series (window_center as the "year" axis for Theil-Sen/MK),
which is the natural unit for a quantity that is only defined per window.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.trends import trend_test, apply_fdr  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"


def main():
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    fits_ok = fits[(fits["product"] == "OISST_v2.1") & (fits["extraction"] == "single_pixel") &
                    (~fits["excluded_low_coverage"])]

    colwell = pd.read_csv(PROC / "colwell.csv")
    colwell_detrended = colwell[colwell["series"] == "detrended"]

    spectral = pd.read_csv(PROC / "spectral.csv")

    cue = pd.read_csv(PROC / "cue_reliability.csv")
    cue_mag = cue[cue["is_default"] == True] if "is_default" in cue.columns else cue

    phase = pd.read_csv(PROC / "phase_circular.csv")

    rows = []

    for site, g in fits_ok.groupby("site"):
        t = trend_test(g["year"].to_numpy(), g["M"].to_numpy())
        rows.append(dict(site=site, metric="M", **t))
        t = trend_test(g["year"].to_numpy(), g["A1"].to_numpy())
        rows.append(dict(site=site, metric="A1", **t))

    for (site, bw), g in colwell_detrended.groupby(["site", "bin_width"]):
        g = g.sort_values("window_center")
        t = trend_test(g["window_center"].to_numpy(), g["P"].to_numpy())
        rows.append(dict(site=site, metric=f"colwell_P_bin{bw}_detrended", **t))

    for site, g in spectral.groupby("site"):
        g = g.sort_values("window_center")
        t = trend_test(g["window_center"].to_numpy(), g["lag1_ac"].to_numpy())
        rows.append(dict(site=site, metric="lag1_ac", **t))

        g_rel = g[g["beta_reliable"]]
        if len(g_rel) >= 4:
            t = trend_test(g_rel["window_center"].to_numpy(), g_rel["beta"].to_numpy())
        else:
            t = dict(slope=np.nan, intercept=np.nan, p_raw=np.nan, p_corrected=np.nan,
                      slope_ci_lo=np.nan, slope_ci_hi=np.nan,
                      trend_raw="insufficient reliable beta windows", n=len(g_rel), years_span=np.nan)
        rows.append(dict(site=site, metric="spectral_beta", **t))

    if "rho_magnitude" in cue_mag.columns:
        for site, g in cue_mag.groupby("site"):
            g = g.dropna(subset=["rho_magnitude"]).sort_values("window_center")
            if len(g) >= 4:
                t = trend_test(g["window_center"].to_numpy(), g["rho_magnitude"].to_numpy())
            else:
                t = dict(slope=np.nan, intercept=np.nan, p_raw=np.nan, p_corrected=np.nan,
                          slope_ci_lo=np.nan, slope_ci_hi=np.nan,
                          trend_raw="insufficient data", n=len(g), years_span=np.nan)
            rows.append(dict(site=site, metric="rho_magnitude", **t))

    for _, r in phase.iterrows():
        p = r["circ_linear_p_permutation"]
        rows.append(dict(site=r["site"], metric="phase_circular_linear", slope=r["circ_linear_r"],
                          intercept=np.nan, slope_ci_lo=np.nan, slope_ci_hi=np.nan, p_raw=p, p_corrected=p,
                          trend_raw=("increasing" if r["circ_linear_r"] > 0 else "decreasing"),
                          n=int(r["n_years"]), years_span=np.nan))

    out = pd.DataFrame(rows)

    reject_raw, p_adj_raw = apply_fdr(out["p_raw"].tolist())
    reject_corr, p_adj_corr = apply_fdr(out["p_corrected"].tolist())
    out["fdr_reject_raw"] = reject_raw
    out["p_raw_fdr_adjusted"] = p_adj_raw
    out["fdr_reject_corrected"] = reject_corr
    out["p_corrected_fdr_adjusted"] = p_adj_corr

    out.to_csv(PROC / "trends.csv", index=False)
    print("Wrote", PROC / "trends.csv", "rows:", len(out))
    print(out[["site", "metric", "slope", "p_raw", "p_corrected", "p_corrected_fdr_adjusted", "fdr_reject_corrected"]].to_string())


if __name__ == "__main__":
    main()
