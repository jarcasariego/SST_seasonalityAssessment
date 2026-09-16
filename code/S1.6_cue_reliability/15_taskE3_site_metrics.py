"""
Task E3: per-site LEVELS and BLOCK DIFFERENCES for all 81 sites (72 new +
9 original), reusing the pipeline's own lib/ functions throughout (same
functions Tasks 4a/4b/4d/7/A/D already used and, where applicable,
already validated in this session). NO moving-window trend tests (invalid
per audit Task 3).

Per site: M, A1, phase DOY, phase R + circular SD (exact sqrt(-2 ln R)),
photoperiod-to-peak-timing R, rho_magnitude/rho_timing full-record levels
(bootstrap CI / permutation p), Colwell P at 3 bin widths (block levels),
MHW metrics (block levels, via the same validated marineHeatWaves call as
Task D), changepoint year for lag1_ac / residual variance / A1 (the
E5(c) test), and lag1_ac early/late blocks reported ONLY as an artefact
diagnostic (explicitly labeled, never presented as a climate finding).

Compute-budget note: rho's bootstrap/permutation counts are reduced from
the 9-site audit's n_boot=5000/n_perm=10000 to n_boot=2000/n_perm=3000 for
the 81-site run, to keep total runtime tractable; still ample for a 95%
CI / p-value at this sample size, and stated explicitly rather than
silently changed.

Reads extension/data/oisst_site_daily_full/*.csv (all years) and
extension/tables/taskE1_site_selection.csv.
Writes extension/tables/taskE3_site_metrics.csv (one row per site).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pingouin as pg
import ruptures as rpt
import marineHeatWaves as mhw
from scipy.stats import pearsonr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.harmonics import fit_harmonic  # noqa: E402
from lib.timeutils import fractional_year  # noqa: E402
from lib.circular import circular_mean_doy, doy_to_angle  # noqa: E402
from lib.detrend import theil_sen_detrend_daily  # noqa: E402
from lib.bootstrap import bootstrap_ci_years  # noqa: E402
from lib.colwell import colwell_PCM, monthly_means  # noqa: E402
from lib.spectral import lag1_autocorr  # noqa: E402
from lib.photoperiod import daylength_hours  # noqa: E402
from lib import cue as cuelib  # noqa: E402
from lib import circular as circ  # noqa: E402

DATA = ROOT / "extension" / "data"
TAB = ROOT / "extension" / "tables"
YEAR_DIR = DATA / "oisst_site_daily_full"

DEFAULT_OFFSET, DEFAULT_WIDTH = 90, 30
BLOCK_LEN = 15
BIN_WIDTHS = [0.5, 1.0, 2.0]
N_BOOT = 2000
N_PERM = 3000
N_BOOT_CP = 1000
SEED = 20260901
DAYS_PER_YEAR = 365.25
MIN_VALID_DAYS_PER_YEAR = 300  # relaxed slightly from the 9-site pipeline's 350, since single-pixel
                                 # global-file extraction has no chunk-boundary/retry machinery; any
                                 # site-year below this is excluded from that year's harmonic fit,
                                 # consistent in spirit with 02_preprocess.py's own threshold logic


def sd_mardia_days(R):
    if not (0 < R <= 1):
        return np.nan
    return np.sqrt(-2 * np.log(R)) / (2 * np.pi) * DAYS_PER_YEAR


def climatology_anomaly(dates, detrended):
    doy = dates.dayofyear
    clim = pd.Series(detrended, index=doy).groupby(level=0).mean()
    return detrended - clim.reindex(doy).to_numpy()


def detect_changepoint(series_years, series_vals, n_boot=N_BOOT_CP, seed=SEED):
    mask = np.isfinite(series_vals)
    series_years, series_vals = np.asarray(series_years)[mask], np.asarray(series_vals)[mask]
    n = len(series_vals)
    if n < 10:
        return np.nan, np.nan, np.nan
    algo = rpt.Binseg(model="l2").fit(series_vals.reshape(-1, 1))
    idx = algo.predict(n_bkps=1)[0]
    cp_year = series_years[idx] if idx < n else series_years[-1]
    seg1_mean, seg2_mean = series_vals[:idx].mean(), series_vals[idx:].mean()
    fitted = np.concatenate([np.full(idx, seg1_mean), np.full(n - idx, seg2_mean)])
    residuals = series_vals - fitted
    rng = np.random.default_rng(seed)
    boot_years = []
    for i in range(n_boot):
        boot_series = fitted + rng.choice(residuals, size=n, replace=True)
        algo_b = rpt.Binseg(model="l2").fit(boot_series.reshape(-1, 1))
        idx_b = algo_b.predict(n_bkps=1)[0]
        boot_years.append(series_years[idx_b] if idx_b < n else series_years[-1])
    lo, hi = np.percentile(boot_years, [5, 95])
    return cp_year, lo, hi


def load_site_daily(site_id):
    frames = []
    for f in sorted(YEAR_DIR.glob("*.csv")):
        df = pd.read_csv(f, parse_dates=["date"])
        sub = df[df.site_id == site_id]
        if len(sub):
            frames.append(sub)
    if not frames:
        return None
    full = pd.concat(frames, ignore_index=True).sort_values("date").reset_index(drop=True)
    full = full.dropna(subset=["sst"])
    return full


def main():
    sites = pd.read_csv(TAB / "taskE1_site_selection.csv")
    results = []

    for row in sites.itertuples():
        t0 = time.time()
        site_id = row.site_id
        g = load_site_daily(site_id)
        if g is None or len(g) < MIN_VALID_DAYS_PER_YEAR * 10:
            print(f"{site_id}: insufficient data, skipping")
            continue

        dates = pd.DatetimeIndex(g["date"])
        values = g["sst"].to_numpy()
        years_all = dates.year.to_numpy()

        # ---- per-year harmonic fits (M, A1, phase) ----
        fit_rows = []
        resid_by_year = {}
        for yr in sorted(np.unique(years_all)):
            m = years_all == yr
            if m.sum() < MIN_VALID_DAYS_PER_YEAR:
                continue
            t = fractional_year(dates[m])
            y = values[m]
            fit = fit_harmonic(t, y, n_harmonics=2)
            fit_rows.append(dict(year=yr, M=fit["M"], A1=fit["harmonics"][1]["A"],
                                  phase_doy=fit["harmonics"][1]["doy_max"]))
            resid_by_year[yr] = fit["resid"][np.isfinite(fit["resid"])]
        fits_df = pd.DataFrame(fit_rows)
        if len(fits_df) < 10:
            print(f"{site_id}: too few valid years ({len(fits_df)}), skipping")
            continue

        y0, y1 = int(fits_df.year.min()), int(fits_df.year.max())
        early_block = (y0, min(y0 + BLOCK_LEN - 1, y1))
        late_block = (max(y1 - BLOCK_LEN + 1, y0), y1)
        n_years_total = y1 - y0 + 1

        M_mean = fits_df["M"].mean()
        A1_mean = fits_df["A1"].mean()
        mean_phase_doy, phase_R = circular_mean_doy(fits_df["phase_doy"].to_numpy(), fits_df["year"].to_numpy())
        phase_sd_days = sd_mardia_days(phase_R)
        approx_ok = True
        sd_approx = np.sqrt(2 * (1 - phase_R)) / (2 * np.pi) * DAYS_PER_YEAR if phase_R >= 0 else np.nan
        if np.isfinite(phase_sd_days) and phase_sd_days > 0:
            approx_ok = abs(phase_sd_days - sd_approx) / phase_sd_days < 0.05

        # ---- photoperiod-to-peak-timing R ----
        clim_peak_doy = fits_df["phase_doy"].mean()
        lo_def, hi_def = cuelib.cue_window_bounds(clim_peak_doy, DEFAULT_OFFSET, DEFAULT_WIDTH)
        lat_c = row.pixel_lat

        detrended, _, _ = theil_sen_detrend_daily(dates, values)
        anomaly = climatology_anomaly(dates, detrended)
        cue_by_year = cuelib.cue_mean_anomaly_by_year(dates, anomaly, lo_def, hi_def)
        target_mag = cuelib.target_peak_magnitude_by_year(dates, detrended)
        target_tim = cuelib.target_peak_timing_by_year(dates, detrended)

        def circ_diff_doy(a, b, days=365.25):
            return (a - b + days / 2) % days - days / 2

        fixed_doy = (lo_def + hi_def) / 2 if lo_def <= hi_def else ((lo_def + hi_def + 365.25) / 2) % 365.25
        common_tt = sorted(set(target_tim.keys()))
        lag_days = np.array([circ_diff_doy(target_tim[y], fixed_doy) for y in common_tt])
        ang_lag = 2 * np.pi * lag_days / 365.25
        photo_R = np.hypot(np.mean(np.cos(ang_lag)), np.mean(np.sin(ang_lag))) if len(lag_days) >= 5 else np.nan

        # ---- rho_magnitude / rho_timing, full record ----
        common_mag = sorted(set(cue_by_year) & set(target_mag))
        rho_mag = rho_mag_lo = rho_mag_hi = np.nan
        if len(common_mag) >= 5:
            pairs_mag = {y: np.array([cue_by_year[y], target_mag[y]]) for y in common_mag}

            def stat_mag(arr):
                arr = np.asarray(arr)
                x, yv = arr[:, 0], arr[:, 1]
                if len(x) < 4 or np.std(x) == 0 or np.std(yv) == 0:
                    return np.nan
                return pearsonr(x, yv)[0]
            rho_mag, rho_mag_lo, rho_mag_hi, _ = bootstrap_ci_years(pairs_mag, stat_mag, n_boot=N_BOOT, seed=SEED)

        common_tim = sorted(set(cue_by_year) & set(target_tim))
        rho_tim = rho_tim_p = np.nan
        if len(common_tim) >= 5:
            x_tim = np.array([cue_by_year[y] for y in common_tim])
            doy_tim = np.array([target_tim[y] for y in common_tim])
            yrs_tim = np.array(common_tim, dtype=float)
            ang_tim = doy_to_angle(doy_tim, yrs_tim)
            rho_tim, _ = pg.circ_corrcl(ang_tim, x_tim)
            rng_perm = np.random.default_rng(SEED)
            perm_r = np.empty(N_PERM)
            for i in range(N_PERM):
                xp = rng_perm.permutation(x_tim)
                perm_r[i], _ = pg.circ_corrcl(ang_tim, xp)
            rho_tim_p = (np.sum(perm_r >= rho_tim) + 1) / (N_PERM + 1)

        # ---- Colwell P, 3 bin widths, block levels ----
        wy, wm, wv = monthly_means(dates, detrended)
        colwell_vals = {}
        for label, (b0, b1) in [("early", early_block), ("late", late_block)]:
            mask = (wy >= b0) & (wy <= b1)
            for bw in BIN_WIDTHS:
                if mask.sum() >= 6:
                    res = colwell_PCM(wv[mask], wm[mask], bin_width=bw)
                    colwell_vals[f"colwell_P_bin{bw}_{label}"] = res["P"]
                else:
                    colwell_vals[f"colwell_P_bin{bw}_{label}"] = np.nan

        # ---- lag1_ac (diagnostic only) + residual variance, blocks + changepoints ----
        annual_lag1 = []
        annual_var = []
        for yr in sorted(resid_by_year):
            r = resid_by_year[yr]
            annual_lag1.append((yr, lag1_autocorr(r)))
            annual_var.append((yr, np.var(r)))
        lag1_years = np.array([a[0] for a in annual_lag1])
        lag1_vals = np.array([a[1] for a in annual_lag1])
        var_vals = np.array([a[1] for a in annual_var])

        def block_val(years, vals, block):
            m = (years >= block[0]) & (years <= block[1])
            return np.nanmean(vals[m]) if m.sum() else np.nan

        lag1_early = block_val(lag1_years, lag1_vals, early_block)
        lag1_late = block_val(lag1_years, lag1_vals, late_block)
        cp_lag1, cp_lag1_lo, cp_lag1_hi = detect_changepoint(lag1_years, lag1_vals)
        cp_var, cp_var_lo, cp_var_hi = detect_changepoint(lag1_years, var_vals)
        cp_a1, cp_a1_lo, cp_a1_hi = detect_changepoint(fits_df["year"].to_numpy(), fits_df["A1"].to_numpy())

        # ---- MHW metrics (block levels), reusing the validated marineHeatWaves call ----
        t_ord = np.array([d.toordinal() for d in dates])
        mhw_metrics = dict(freq_early=np.nan, freq_late=np.nan, dur_early=np.nan, dur_late=np.nan,
                            cum_int_early=np.nan, cum_int_late=np.nan)
        try:
            clim_start = max(y0, 1982)
            clim_end = min(clim_start + 29, y1)
            mhws, _ = mhw.detect(t_ord, values.copy(), climatologyPeriod=[clim_start, clim_end])
            for label, block in [("early", early_block), ("late", late_block)]:
                ev_idx = [i for i in range(mhws["n_events"]) if block[0] <= dates[mhws["index_peak"][i]].year <= block[1]]
                nyr = block[1] - block[0] + 1
                if ev_idx:
                    durs = np.array([mhws["duration"][i] for i in ev_idx])
                    cums = np.array([mhws["intensity_cumulative"][i] for i in ev_idx])
                    mhw_metrics[f"freq_{label}"] = len(ev_idx) / nyr
                    mhw_metrics[f"dur_{label}"] = durs.mean()
                    mhw_metrics[f"cum_int_{label}"] = cums.sum() / nyr
                else:
                    mhw_metrics[f"freq_{label}"] = 0.0
        except Exception as e:
            print(f"  {site_id}: MHW detection failed: {e}")

        results.append(dict(
            site_id=site_id, region=row.region, pixel_lat=row.pixel_lat, pixel_lon=row.pixel_lon,
            n_years=n_years_total, first_year=y0, last_year=y1,
            M=M_mean, A1=A1_mean, phase_doy=mean_phase_doy, phase_R=phase_R,
            phase_sd_days=phase_sd_days, phase_sd_approx_adequate=approx_ok,
            photoperiod_R=photo_R,
            rho_magnitude=rho_mag, rho_magnitude_ci_lo=rho_mag_lo, rho_magnitude_ci_hi=rho_mag_hi,
            rho_timing=rho_tim, rho_timing_perm_p=rho_tim_p,
            **colwell_vals, **mhw_metrics,
            lag1_ac_early_DIAGNOSTIC_ONLY=lag1_early, lag1_ac_late_DIAGNOSTIC_ONLY=lag1_late,
            changepoint_lag1ac=cp_lag1, changepoint_lag1ac_ci_lo=cp_lag1_lo, changepoint_lag1ac_ci_hi=cp_lag1_hi,
            changepoint_residvar=cp_var, changepoint_residvar_ci_lo=cp_var_lo, changepoint_residvar_ci_hi=cp_var_hi,
            changepoint_A1=cp_a1, changepoint_A1_ci_lo=cp_a1_lo, changepoint_A1_ci_hi=cp_a1_hi,
        ))
        print(f"{site_id} [{row.region}]: M={M_mean:.2f} A1={A1_mean:.2f} phase_R={phase_R:.3f} "
              f"rho_mag={rho_mag:.3f} cp_lag1={cp_lag1} cp_A1={cp_a1}  ({time.time()-t0:.1f}s)")

    out = pd.DataFrame(results)
    out.to_csv(TAB / "taskE3_site_metrics.csv", index=False)
    print(f"\nWrote {TAB / 'taskE3_site_metrics.csv'}, {len(out)} sites")


if __name__ == "__main__":
    main()
