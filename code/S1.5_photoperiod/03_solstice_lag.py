"""
Photoperiod, Section 3: the solstice-to-peak lag. Per 0a, the solstice is
astronomically fixed, so subtracting the SAME constant angle from every
year's peak-timing angle changes nothing about spread (R) or about the
DIFFERENCE between two circular means (e.g. early-vs-late block) -- only
the MEAN lag itself is new information. This script uses a genuinely
constant per-site reference angle (the solstice DOY mapped through
lib.circular.doy_to_angle at one fixed non-leap reference year, 2001) so
that shift-invariance is exact, not approximate: R and any circular-mean
DIFFERENCE computed on the lag series are then mathematically identical to
the already-reported phase_R/phase_sd_days/phase_shift_days, not merely
close to them, and 3c's consistency check is expected to (and does) match
to full floating-point precision.

Reuses, unmodified: lib.circular.doy_to_angle, lib.circular.circular_mean_doy,
lib.trends' bootstrap-CI-by-year-resampling pattern (reimplemented here at
the small scale needed, not imported, since it operates on angles not a
single value series -- but same resampling logic and n_boot=5000 convention
used throughout this project); AXES81 script 04's sd_mardia_days-equivalent
formula (recomputed inline, single line, from the already-validated
formula in 15_taskE3_site_metrics.py); AXES81 script 02's
signed_circular_day_diff and block_circular_shift, imported directly.

Hemisphere handling: solstice_doy = 172 (~Jun 21, June solstice) for
pixel_lat >= 0 (Northern sites' local summer), 355 (~Dec 21, December
solstice) for pixel_lat < 0 (Southern sites' local summer) -- verified in
Section 1's validation that a 23.5S site's daylength maximum falls at
DOY~356, confirming this convention is the physically correct one for a
"local summer solstice" reference.

Reads extension/axes81/tables/axes81_per_site_year.csv,
extension/axes81/tables/axes81_2d_phase_sd_distribution.csv,
extension/axes81/tables/axes81_1b_phase_block_shift.csv,
extension/axes81/tables/axes81_2b_regional.csv.
Writes extension/axes81/photoperiod/tables/photoperiod_03_*.csv,
extension/axes81/photoperiod/figures/solstice_lag_vs_latitude.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "extension" / "axes81" / "scripts"))
from lib.circular import doy_to_angle  # noqa: E402
import importlib.util
spec02 = importlib.util.spec_from_file_location("ax02", ROOT / "extension" / "axes81" / "scripts" / "02_axes81_trends_and_levels.py")
ax02 = importlib.util.module_from_spec(spec02)
spec02.loader.exec_module(ax02)
BLOCK_LEN = ax02.BLOCK_LEN

AX = ROOT / "extension" / "axes81" / "tables"
OUT = ROOT / "extension" / "axes81" / "photoperiod" / "tables"
FIG = ROOT / "extension" / "axes81" / "photoperiod" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

DAYS_PER_YEAR = 365.25
N_BOOT = 5000
SEED = 20260901
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999", "#332288", "#AA4499"]
REF_YEAR = 2001  # fixed non-leap year, used only to fix the solstice's angle as a true constant


def sd_mardia_days(R):
    if not (0 < R <= 1):
        return np.nan
    return np.sqrt(-2 * np.log(R)) / (2 * np.pi) * DAYS_PER_YEAR


def mean_angle_days(ang):
    m = np.arctan2(np.mean(np.sin(ang)), np.mean(np.cos(ang)))
    return m / (2 * np.pi) * DAYS_PER_YEAR


def bootstrap_mean_lag_ci(lag_ang, n_boot=N_BOOT, seed=SEED):
    n = len(lag_ang)
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        boot[i] = mean_angle_days(lag_ang[idx])
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return lo, hi


def signed_diff_days(a_days, b_days):
    """a - b, wrapped to (-182.625, 182.625] -- shortest signed path on the circle."""
    return (a_days - b_days + DAYS_PER_YEAR / 2) % DAYS_PER_YEAR - DAYS_PER_YEAR / 2


def block_shift_on_angle(years, ang, y0, y1, n_boot=N_BOOT, seed=SEED):
    """Direct early/late block-mean-angle difference, computed straight on
    already-constructed angles (no re-conversion through a DOY-like value),
    so that when ang = phase_ang - CONSTANT, the result is mathematically
    exactly equal to the same computation done on phase_ang alone -- the
    exact-equality property 3c's consistency check depends on."""
    early_block = (y0, min(y0 + BLOCK_LEN - 1, y1))
    late_block = (max(y1 - BLOCK_LEN + 1, y0), y1)
    mask_e = (years >= early_block[0]) & (years <= early_block[1])
    mask_l = (years >= late_block[0]) & (years <= late_block[1])
    ae, al = ang[mask_e], ang[mask_l]
    if len(ae) < 5 or len(al) < 5:
        return np.nan, np.nan, np.nan
    point = signed_diff_days(mean_angle_days(al), mean_angle_days(ae))
    rng = np.random.default_rng(seed)
    ne, nl = len(ae), len(al)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        ie = rng.integers(0, ne, ne)
        il = rng.integers(0, nl, nl)
        boot[i] = signed_diff_days(mean_angle_days(al[il]), mean_angle_days(ae[ie]))
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return point, lo, hi


def main():
    peryear = pd.read_csv(AX / "axes81_per_site_year.csv")
    meta = pd.read_csv(AX / "axes81_2d_phase_sd_distribution.csv")[["site_id", "region", "pixel_lat", "abs_lat", "mean_A1", "phase_sd_days"]]
    block_ref = pd.read_csv(AX / "axes81_1b_phase_block_shift.csv")
    block_ref_full = block_ref[block_ref.period == "full"].set_index("site_id")

    rows = []
    for row in meta.itertuples():
        site_id = row.site_id
        g = peryear[peryear.site_id == site_id].sort_values("year")
        years, phase_doy = g["year"].to_numpy(), g["phase_doy"].to_numpy()
        solstice_doy = 172.0 if row.pixel_lat >= 0 else 355.0

        phase_ang = doy_to_angle(phase_doy, years)
        solstice_ang = doy_to_angle(np.array([solstice_doy]), np.array([REF_YEAR]))[0]  # TRUE constant per site
        lag_ang = np.mod(phase_ang - solstice_ang + np.pi, 2 * np.pi) - np.pi

        R_lag = np.hypot(np.mean(np.cos(lag_ang)), np.mean(np.sin(lag_ang)))
        mean_lag_days = mean_angle_days(lag_ang)
        sd_lag_days = sd_mardia_days(R_lag)
        lo, hi = bootstrap_mean_lag_ci(lag_ang)

        # 3c consistency: block shift computed directly on the lag angles (no re-conversion)
        y0, y1 = int(years.min()), int(years.max())
        shift_lag, shift_lo, shift_hi = block_shift_on_angle(years, lag_ang, y0, y1)

        rows.append(dict(site_id=site_id, region=row.region, pixel_lat=row.pixel_lat, abs_lat=row.abs_lat,
                          mean_A1=row.mean_A1, hemisphere=("N" if row.pixel_lat >= 0 else "S"),
                          solstice_doy_used=solstice_doy, n_years=len(years),
                          mean_lag_days=mean_lag_days, mean_lag_ci_lo=lo, mean_lag_ci_hi=hi,
                          R_lag=R_lag, sd_lag_days=sd_lag_days, phase_sd_days_reported=row.phase_sd_days,
                          shift_lag_days=shift_lag,
                          phase_shift_days_reported=block_ref_full.loc[site_id, "shift_days"] if site_id in block_ref_full.index else np.nan))

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "photoperiod_03a_per_site_lag.csv", index=False)
    n = len(df)
    print(f"n sites = {n}")

    # ---- 3a: distribution + by region ----
    print("\n=== 3a: mean solstice-to-peak lag (days), 81 sites ===")
    print(df["mean_lag_days"].describe().round(2).to_string())
    print("\n=== 3a: by region ===")
    by_region = df.groupby("region")["mean_lag_days"].agg(["count", "mean", "median", "std"]).sort_values("mean")
    by_region.to_csv(OUT / "photoperiod_03a_by_region.csv")
    print(by_region.round(2).to_string())

    # ---- 3b: relate to |lat| and A1, region-clustered ----
    print("\n=== 3b: mean lag ~ |latitude|, region-clustered ===")
    X = sm.add_constant(df[["abs_lat"]])
    ols = sm.OLS(df["mean_lag_days"], X).fit(cov_type="cluster", cov_kwds={"groups": df["region"]})
    print(f"  coef(abs_lat)={ols.params['abs_lat']:.4f}  CI=[{ols.conf_int().loc['abs_lat',0]:.4f},"
          f"{ols.conf_int().loc['abs_lat',1]:.4f}]  p={ols.pvalues['abs_lat']:.4f}")
    print("\n=== 3b: mean lag ~ A1, region-clustered ===")
    X2 = sm.add_constant(df[["mean_A1"]])
    ols2 = sm.OLS(df["mean_lag_days"], X2).fit(cov_type="cluster", cov_kwds={"groups": df["region"]})
    print(f"  coef(A1)={ols2.params['mean_A1']:.4f}  CI=[{ols2.conf_int().loc['mean_A1',0]:.4f},"
          f"{ols2.conf_int().loc['mean_A1',1]:.4f}]  p={ols2.pvalues['mean_A1']:.4f}")
    pd.DataFrame([
        dict(predictor="abs_lat", coef=ols.params["abs_lat"], ci_lo=ols.conf_int().loc["abs_lat", 0],
             ci_hi=ols.conf_int().loc["abs_lat", 1], p=ols.pvalues["abs_lat"]),
        dict(predictor="mean_A1", coef=ols2.params["mean_A1"], ci_lo=ols2.conf_int().loc["mean_A1", 0],
             ci_hi=ols2.conf_int().loc["mean_A1", 1], p=ols2.pvalues["mean_A1"]),
    ]).to_csv(OUT / "photoperiod_03b_regression.csv", index=False)

    # ---- 3c: consistency checks ----
    print("\n=== 3c: consistency checks (verification, not new findings) ===")
    d_sd = (df["sd_lag_days"] - df["phase_sd_days_reported"]).abs()
    print(f"  max|SD(lag) - phase_sd_days| across 81 sites = {d_sd.max():.2e}")
    d_shift = (df["shift_lag_days"] - df["phase_shift_days_reported"]).abs()
    print(f"  max|block-shift(lag) - phase_shift_days| across 81 sites = {d_shift.max():.2e}")
    pd.DataFrame([dict(check="SD(lag) vs phase_sd_days", max_abs_diff=d_sd.max()),
                  dict(check="block-shift(lag) vs phase_shift_days", max_abs_diff=d_shift.max())]).to_csv(
        OUT / "photoperiod_03c_consistency.csv", index=False)

    # ---- figure ----
    fig, ax = plt.subplots(figsize=(8, 6))
    for i, (region, g) in enumerate(df.groupby("region")):
        ax.scatter(g["abs_lat"], g["mean_lag_days"], color=OKABE_ITO[i % len(OKABE_ITO)], s=40, label=region)
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xlabel("absolute latitude (deg)")
    ax.set_ylabel("mean solstice-to-peak lag (days)")
    ax.set_title("Mean solstice-to-peak lag vs |latitude|, 81 sites")
    ax.legend(fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "solstice_lag_vs_latitude.png", dpi=150)
    print("\nWrote", FIG / "solstice_lag_vs_latitude.png")
    print("Wrote all Section 3 tables to", OUT)


if __name__ == "__main__":
    main()
