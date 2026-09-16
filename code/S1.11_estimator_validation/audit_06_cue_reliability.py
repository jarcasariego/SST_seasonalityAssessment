"""
Cue reliability rho (task 3.3c) and the photoperiod reference.

For each site:
  1. Fit the site's climatological peak DOY (mean, across all years, of the
     per-year fitted phase from 03_harmonic_fits.py) -- this defines the
     cue window via an offset from climatology, hemisphere-agnostically
     (see lib/cue.py docstring).
  2. Detrend the daily series with the same Theil-Sen method used in
     04_colwell.py / section 3.4.
  3. Compute cue-window mean anomaly per year (anomaly = detrended value
     minus the day-of-year climatological mean, so the cue signal is a
     true anomaly, not just raw temperature).
  4. Compute two targets per year: peak magnitude (max of 7-day rolling
     mean, detrended) and peak timing (DOY of that max).
  5. rho = correlation(cue, target) in moving 15-year windows, with
     bootstrap CIs (year-resampling, n>=5000).
  6. Sensitivity: repeat for offsets {60,90,120} days x widths {15,30,45}
     days (default 90/30).
  7. Photoperiod reference: Forsythe-model daylength at a FIXED calendar
     date (the climatological cue-window center date, held fixed across
     years) vs. that year's thermal peak timing, same windowing.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib import cue as cuelib  # noqa: E402
from lib import circular as circ  # noqa: E402
from lib.photoperiod import daylength_hours  # noqa: E402
from lib.bootstrap import bootstrap_ci_years  # noqa: E402
from lib.sites import SITES  # noqa: E402
from lib.detrend import theil_sen_detrend_daily  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
WINDOW_LEN = 15
OFFSETS = [60, 90, 120]
WIDTHS = [15, 30, 45]
DEFAULT_OFFSET, DEFAULT_WIDTH = 90, 30
SEED = 12345
N_BOOT = 5000




def climatology_anomaly(dates: pd.DatetimeIndex, detrended: np.ndarray):
    doy = dates.dayofyear
    clim = pd.Series(detrended, index=doy).groupby(level=0).mean()
    anomaly = detrended - clim.reindex(doy).to_numpy()
    return anomaly


def moving_windows(years: np.ndarray, length: int):
    years = np.sort(np.unique(years))
    return [(int(s), int(s + length - 1)) for s in years if s + length - 1 <= years.max()]


def main():
    daily = pd.read_csv(PROC / "daily_sst.csv", parse_dates=["date"])
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    sub = daily[(daily["product"] == "OISST_v2.1") & (daily["extraction"] == "single_pixel")]

    records = []
    sensitivity_records = []

    for site, g in sub.groupby("site"):
        g = g.sort_values("date").reset_index(drop=True)
        dates = pd.DatetimeIndex(g["date"])
        values = g["sst"].to_numpy()
        detrended, slope_per_day, slope_per_year = theil_sen_detrend_daily(dates, values)
        anomaly = climatology_anomaly(dates, detrended)

        fit_site = fits[(fits["site"] == site) & (fits["product"] == "OISST_v2.1") &
                         (fits["extraction"] == "single_pixel") & (~fits["excluded_low_coverage"])]
        clim_peak_doy = fit_site["phase_doy"].mean()
        if not np.isfinite(clim_peak_doy):
            print(f"skip {site}: no valid climatological peak")
            continue

        target_mag = cuelib.target_peak_magnitude_by_year(dates, detrended)
        target_tim = cuelib.target_peak_timing_by_year(dates, detrended)

        lat_c = SITES[site]["oisst"][0]

        for offset in OFFSETS:
            for width in WIDTHS:
                lo, hi = cuelib.cue_window_bounds(clim_peak_doy, offset, width)
                cue_by_year = cuelib.cue_mean_anomaly_by_year(dates, anomaly, lo, hi)

                is_default = (offset == DEFAULT_OFFSET and width == DEFAULT_WIDTH)
                years_avail = dates.year.unique()
                windows = moving_windows(years_avail, WINDOW_LEN)

                for (w0, w1) in windows:
                    cue_w = {y: v for y, v in cue_by_year.items() if w0 <= y <= w1}
                    mag_w = {y: v for y, v in target_mag.items() if w0 <= y <= w1}
                    tim_w = {y: v for y, v in target_tim.items() if w0 <= y <= w1}

                    r_mag, p_mag, n_mag = cuelib.rho_magnitude(cue_w, mag_w)
                    r_tim, p_tim, n_tim = cuelib.rho_timing(cue_w, tim_w)

                    ci_mag = (np.nan, np.nan)
                    if is_default and n_mag >= 5:
                        # Bootstrap CI only for the default offset/width
                        # (used in the figure and results); the other 8
                        # sensitivity combinations only need the point
                        # estimate (see output/sensitivity.md), which keeps
                        # runtime from scaling by 9x for a CI nobody reads.
                        common = sorted(set(cue_w) & set(mag_w))
                        pairs = {y: np.array([cue_w[y], mag_w[y]]) for y in common}

                        def _pearson_stat(arr):
                            arr = np.asarray(arr)
                            xs, ys = arr[:, 0], arr[:, 1]
                            if len(xs) < 4 or np.std(xs) == 0 or np.std(ys) == 0:
                                return np.nan
                            return pearsonr(xs, ys)[0]

                        _, lo_ci, hi_ci, _ = bootstrap_ci_years(pairs, _pearson_stat, n_boot=N_BOOT, seed=SEED)
                        ci_mag = (lo_ci, hi_ci)

                    rec = dict(site=site, window_start=w0, window_end=w1, window_center=(w0 + w1) / 2,
                               offset_days=offset, width_days=width, is_default=is_default,
                               rho_magnitude=r_mag, rho_magnitude_p=p_mag, n_years_magnitude=n_mag,
                               rho_magnitude_ci_lo=ci_mag[0], rho_magnitude_ci_hi=ci_mag[1],
                               rho_timing=r_tim, rho_timing_p=p_tim, n_years_timing=n_tim)
                    if is_default:
                        records.append(rec)
                    else:
                        sensitivity_records.append(rec)

        # Photoperiod reference: daylength at fixed calendar date (default cue
        # window center, expressed as a fixed DOY) vs. thermal peak timing.
        lo_def, hi_def = cuelib.cue_window_bounds(clim_peak_doy, DEFAULT_OFFSET, DEFAULT_WIDTH)
        fixed_doy = (lo_def + hi_def) / 2 if lo_def <= hi_def else ((lo_def + hi_def + 365.25) / 2) % 365.25
        photo_fixed = daylength_hours(np.array([fixed_doy]), lat_c)[0]

        years_avail = dates.year.unique()
        windows = moving_windows(years_avail, WINDOW_LEN)
        for (w0, w1) in windows:
            tim_w = {y: v for y, v in target_tim.items() if w0 <= y <= w1}
            if len(tim_w) < 5:
                continue
            yrs = np.array(sorted(tim_w.keys()), dtype=float)
            doy_targets = np.array([tim_w[y] for y in sorted(tim_w.keys())])
            # photoperiod at the fixed calendar date is constant across years by
            # construction; what's informative is its (constant) value vs. how
            # well that date predicts subsequent peak timing, tracked via the
            # circular-linear correlation of thermal peak timing with year
            # itself is not the point -- report the raw photoperiod value and,
            # separately, the year-over-year drift in (peak_doy - fixed_doy).
            lag_days = ((doy_targets - fixed_doy + 182.625) % 365.25) - 182.625
            records.append(dict(site=site, window_start=w0, window_end=w1, window_center=(w0 + w1) / 2,
                                 offset_days=DEFAULT_OFFSET, width_days=DEFAULT_WIDTH, is_default=True,
                                 photoperiod_fixed_date_doy=fixed_doy, photoperiod_hours=photo_fixed,
                                 mean_lag_peak_minus_fixed_date_days=np.nanmean(lag_days),
                                 std_lag_peak_minus_fixed_date_days=np.nanstd(lag_days),
                                 n_years_photoperiod=len(tim_w),
                                 metric_type="photoperiod_reference"))

    df = pd.DataFrame(records)
    df.to_csv(PROC / "cue_reliability.csv", index=False)
    print("Wrote", PROC / "cue_reliability.csv", "rows:", len(df))

    df_sens = pd.DataFrame(sensitivity_records)
    df_sens.to_csv(PROC / "cue_reliability_sensitivity.csv", index=False)
    print("Wrote", PROC / "cue_reliability_sensitivity.csv", "rows:", len(df_sens))


if __name__ == "__main__":
    main()
