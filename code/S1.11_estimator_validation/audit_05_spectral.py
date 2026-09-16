"""
Residual autocorrelation structure ("environmental colour"), task 3.3b:
per site, moving 15-year windows on the daily two-harmonic residuals
(from 03_harmonic_fits.py): lag-1 autocorrelation, e-folding decorrelation
timescale, and spectral exponent beta (with its fit R2, reported honestly
per spec -- if the log-log relationship is poorly linear we say so rather
than presenting beta as reliable).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.spectral import lag1_autocorr, efolding_timescale, spectral_slope  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
WINDOW_LEN = 15
BETA_R2_UNRELIABLE_THRESHOLD = 0.5  # below this, flag beta as unreliable rather than hide it


def moving_windows(years: np.ndarray, length: int):
    years = np.sort(np.unique(years))
    out = []
    for start in years:
        end = start + length - 1
        if end <= years.max():
            out.append((int(start), int(end)))
    return out


def main():
    resid = pd.read_csv(PROC / "harmonic_residuals.csv", parse_dates=["date"])
    sub = resid[(resid["product"] == "OISST_v2.1") & (resid["extraction"] == "single_pixel")]

    records = []
    for site, g in sub.groupby("site"):
        g = g.sort_values("date").reset_index(drop=True)
        dates = pd.DatetimeIndex(g["date"])
        r = g["resid"].to_numpy()
        years_avail = dates.year.unique()
        windows = moving_windows(years_avail, WINDOW_LEN)

        for (w0, w1) in windows:
            m = (dates.year >= w0) & (dates.year <= w1)
            rw = r[m]
            lag1 = lag1_autocorr(rw)
            efold = efolding_timescale(rw)
            beta, r2, n_freq = spectral_slope(rw, dt_days=1.0, period_band_days=(10, 730))
            records.append(dict(site=site, window_start=w0, window_end=w1,
                                 window_center=(w0 + w1) / 2, lag1_ac=lag1,
                                 efolding_days=efold, beta=beta, beta_fit_R2=r2,
                                 beta_n_freq=n_freq,
                                 beta_reliable=bool(np.isfinite(r2) and r2 >= BETA_R2_UNRELIABLE_THRESHOLD)))

    out = pd.DataFrame(records)
    out.to_csv(PROC / "spectral.csv", index=False)
    print("Wrote", PROC / "spectral.csv", "rows:", len(out))
    if len(out):
        n_unreliable = (~out["beta_reliable"]).sum()
        print(f"{n_unreliable}/{len(out)} site-windows have beta fit R2 < {BETA_R2_UNRELIABLE_THRESHOLD} (flagged unreliable)")


if __name__ == "__main__":
    main()
