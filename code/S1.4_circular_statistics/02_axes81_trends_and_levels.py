"""
Axes81, Sections 1b/1c/1d: per-site trends (M, A1, phase) full-record and
1982-2006-only (0b), and per-site levels (phase R, circular SD in days,
Colwell P at 3 bin widths, full record).

Reuses unmodified: lib.trends.trend_test (Theil-Sen + original and
Hamed-Rao Mann-Kendall, bootstrap slope CI), lib.trends.apply_fdr (BH),
lib.circular.circular_linear_trend_test (circular-linear correlation +
permutation test), lib.circular.circular_mean_doy, lib.colwell.colwell_PCM
+ monthly_means, lib.detrend.theil_sen_detrend_daily. The exact circular-SD-
in-days formula and its small-dispersion-approximation adequacy flag are
reused from 15_taskE3_site_metrics.py (sd_mardia_days, approx_ok logic)
rather than reimplemented.

Phase trend effect size: first/last 15 non-overlapping years' circular
mean phase (circular_mean_doy, unmodified), difference expressed as a
SIGNED day shift with proper circular wraparound (new, minimal arithmetic,
sanity-checked against hand-picked wraparound cases below main()), with a
block-bootstrap CI (resample years within each block with replacement,
recompute, difference) -- same block-bootstrap pattern already used for
MHW duration in checks/scripts/03_check2d_moving_baseline.py.

FDR families: BH correction is applied separately within each of the six
(axis x period) families of 81 site-level p-values -- M-full, M-pre2007,
A1-full, A1-pre2007, phase-full, phase-pre2007 -- not pooled across axes
or periods, since these are the natural coherent families of repeated
tests.

Reads extension/axes81/tables/axes81_per_site_year.csv,
extension/data/oisst_site_daily_full/*.csv,
extension/tables/taskE1_site_selection.csv.
Writes extension/axes81/tables/axes81_1b_trends.csv,
extension/axes81/tables/axes81_1b_phase_block_shift.csv,
extension/axes81/tables/axes81_1c_levels.csv.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "extension" / "scripts"))
import importlib.util
spec_e4 = importlib.util.spec_from_file_location("e4", ROOT / "extension" / "scripts" / "16_taskE4_distributional_analysis.py")
e4 = importlib.util.module_from_spec(spec_e4)
spec_e4.loader.exec_module(e4)
spec_e3 = importlib.util.spec_from_file_location("e3", ROOT / "extension" / "scripts" / "15_taskE3_site_metrics.py")
e3 = importlib.util.module_from_spec(spec_e3)
spec_e3.loader.exec_module(e3)

from lib.trends import trend_test, apply_fdr  # noqa: E402
from lib.circular import circular_linear_trend_test, circular_mean_doy, doy_to_angle, angle_to_doy  # noqa: E402
from lib.colwell import colwell_PCM, monthly_means  # noqa: E402
from lib.detrend import theil_sen_detrend_daily  # noqa: E402

TAB = ROOT / "extension" / "tables"
OUT = ROOT / "extension" / "axes81" / "tables"

CUTOFF_YEAR = 2006
BLOCK_LEN = 15
N_PERM = 10000
N_BOOT = 5000
N_BOOT_BLOCK = 2000
SEED = 20260901
BIN_WIDTHS = [0.5, 1.0, 2.0]
DAYS_PER_YEAR = 365.25


def signed_circular_day_diff(late_doy, early_doy):
    """Shortest signed day-shift from early_doy to late_doy on a 365.25-day
    circle, e.g. early=350, late=10 -> +20 (not -340)."""
    d = (late_doy - early_doy + DAYS_PER_YEAR / 2) % DAYS_PER_YEAR - DAYS_PER_YEAR / 2
    return d


def _sanity_check_signed_diff():
    # DAYS_PER_YEAR=365.25 throughout, so a wraparound shift is 365.25-based,
    # e.g. early=350,late=10 goes forward (365.25-350)+10=25.25 days, not 20 --
    # hand-verified arithmetic below, not assumed.
    cases = [
        ((350, 10), 25.25),    # forward through year-end: (365.25-350)+10
        ((10, 350), -25.25),   # exact negative of the above
        ((100, 120), 20.0),    # no wraparound needed
        ((120, 100), -20.0),
        ((364, 1), 2.25),      # forward through year-end: (365.25-364)+1
    ]
    for (early, late), expected in cases:
        got = signed_circular_day_diff(late, early)
        assert abs(got - expected) < 1e-6, f"signed_circular_day_diff({late},{early})={got}, expected {expected}"
    print("signed_circular_day_diff sanity checks passed:", [c[1] for c in cases])


def block_circular_shift(years, doy, y0, y1, n_boot=N_BOOT_BLOCK, seed=SEED):
    """Early block = first 15 non-overlapping years, late = last 15, both
    dynamically bounded within [y0,y1] (same pattern as Task E3 / Check2d).
    Returns (point_diff_days, ci_lo, ci_hi, early_block, late_block)."""
    early_block = (y0, min(y0 + BLOCK_LEN - 1, y1))
    late_block = (max(y1 - BLOCK_LEN + 1, y0), y1)
    mask_e = (years >= early_block[0]) & (years <= early_block[1])
    mask_l = (years >= late_block[0]) & (years <= late_block[1])
    ye, de = years[mask_e], doy[mask_e]
    yl, dl = years[mask_l], doy[mask_l]
    if len(ye) < 5 or len(yl) < 5:
        return np.nan, np.nan, np.nan, early_block, late_block

    mean_e, _ = circular_mean_doy(de, ye)
    mean_l, _ = circular_mean_doy(dl, yl)
    point = signed_circular_day_diff(mean_l, mean_e)

    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    ne, nl = len(de), len(dl)
    for i in range(n_boot):
        ie = rng.integers(0, ne, ne)
        il = rng.integers(0, nl, nl)
        me, _ = circular_mean_doy(de[ie], ye[ie])
        ml, _ = circular_mean_doy(dl[il], yl[il])
        boot[i] = signed_circular_day_diff(ml, me)
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return point, lo, hi, early_block, late_block


def main():
    _sanity_check_signed_diff()

    peryear = pd.read_csv(OUT / "axes81_per_site_year.csv")
    sites = pd.read_csv(TAB / "taskE1_site_selection.csv")

    trend_rows = []
    block_rows = []
    level_rows = []

    for row in sites.itertuples():
        t0 = time.time()
        site_id = row.site_id
        g_year = peryear[peryear.site_id == site_id].sort_values("year")
        if len(g_year) < 10:
            print(f"{site_id}: insufficient site-years, skipping")
            continue
        years_full = g_year["year"].to_numpy()
        M_full, A1_full, phase_full = g_year["M"].to_numpy(), g_year["A1"].to_numpy(), g_year["phase_doy"].to_numpy()

        mask_pre = years_full <= CUTOFF_YEAR
        years_pre, M_pre, A1_pre, phase_pre = years_full[mask_pre], M_full[mask_pre], A1_full[mask_pre], phase_full[mask_pre]

        for period, yrs, mvals, avals, pvals in [
            ("full", years_full, M_full, A1_full, phase_full),
            ("pre2007", years_pre, M_pre, A1_pre, phase_pre),
        ]:
            if len(yrs) < 8:
                continue
            tm = trend_test(yrs, mvals, n_boot=N_BOOT, seed=SEED)
            ta = trend_test(yrs, avals, n_boot=N_BOOT, seed=SEED)
            r_cl, p_perm, _ = circular_linear_trend_test(pvals, yrs, n_perm=N_PERM, seed=SEED)

            for axis, t in [("M", tm), ("A1", ta)]:
                trend_rows.append(dict(site_id=site_id, region=row.region, axis=axis, period=period,
                                        slope=t["slope"], slope_ci_lo=t["slope_ci_lo"], slope_ci_hi=t["slope_ci_hi"],
                                        p_raw=t["p_raw"], p_hamedrao=t["p_corrected"], n=t["n"]))
            trend_rows.append(dict(site_id=site_id, region=row.region, axis="phase", period=period,
                                    slope=r_cl, slope_ci_lo=np.nan, slope_ci_hi=np.nan,
                                    p_raw=p_perm, p_hamedrao=np.nan, n=len(yrs)))

            y0, y1 = int(yrs.min()), int(yrs.max())
            shift, lo, hi, eb, lb = block_circular_shift(yrs, pvals, y0, y1)
            block_rows.append(dict(site_id=site_id, region=row.region, period=period,
                                    early_block=f"{eb[0]}-{eb[1]}", late_block=f"{lb[0]}-{lb[1]}",
                                    shift_days=shift, shift_ci_lo=lo, shift_ci_hi=hi))

        # ---- 1c levels, full record ----
        mean_doy, phase_R = circular_mean_doy(phase_full, years_full)
        phase_sd_days = e3.sd_mardia_days(phase_R)
        sd_approx = np.sqrt(2 * (1 - phase_R)) / (2 * np.pi) * DAYS_PER_YEAR if phase_R >= 0 else np.nan
        approx_ok = (abs(phase_sd_days - sd_approx) / phase_sd_days < 0.05) if (np.isfinite(phase_sd_days) and phase_sd_days > 0) else False

        g = e4.load_site_daily(site_id)
        colwell_vals = {}
        if g is not None:
            dates = pd.DatetimeIndex(g["date"])
            values = g["sst"].to_numpy()
            detrended, _, _ = theil_sen_detrend_daily(dates, values)
            wy, wm, wv = monthly_means(dates, detrended)
            for bw in BIN_WIDTHS:
                res = colwell_PCM(wv, wm, bin_width=bw)
                colwell_vals[f"colwell_P_bin{bw}"] = res["P"]
                colwell_vals[f"colwell_S_bin{bw}"] = res["S"] if "S" in res else np.nan

        level_rows.append(dict(site_id=site_id, region=row.region, pixel_lat=row.pixel_lat, pixel_lon=row.pixel_lon,
                                mean_phase_doy=mean_doy, phase_R=phase_R, phase_sd_days=phase_sd_days,
                                small_dispersion_approx_ok=approx_ok, **colwell_vals))
        if row.Index % 20 == 0:
            print(f"{site_id}: phase_R={phase_R:.3f} phase_sd_days={phase_sd_days:.2f} "
                  f"approx_ok={approx_ok}  ({time.time()-t0:.1f}s)")

    trend_df = pd.DataFrame(trend_rows)
    block_df = pd.DataFrame(block_rows)
    level_df = pd.DataFrame(level_rows)

    # ---- FDR, six families: (M,A1,phase) x (full,pre2007) ----
    for axis in ["M", "A1", "phase"]:
        for period in ["full", "pre2007"]:
            m = (trend_df.axis == axis) & (trend_df.period == period)
            reject, p_adj = apply_fdr(trend_df.loc[m, "p_raw"].to_numpy())
            trend_df.loc[m, "p_fdr"] = p_adj
            trend_df.loc[m, "fdr_significant"] = reject

    trend_df.to_csv(OUT / "axes81_1b_trends.csv", index=False)
    block_df.to_csv(OUT / "axes81_1b_phase_block_shift.csv", index=False)
    level_df.to_csv(OUT / "axes81_1c_levels.csv", index=False)

    print("\n=== summary: detection counts after FDR, by axis x period ===")
    print(trend_df.groupby(["axis", "period"])["fdr_significant"].sum())
    print("\nWrote", OUT / "axes81_1b_trends.csv")
    print("Wrote", OUT / "axes81_1b_phase_block_shift.csv")
    print("Wrote", OUT / "axes81_1c_levels.csv")


if __name__ == "__main__":
    main()
