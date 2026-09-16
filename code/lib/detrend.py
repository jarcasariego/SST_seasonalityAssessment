"""
Shared daily-series detrending, used everywhere the pipeline needs a
"detrended" daily SST series (Colwell P on detrended series, cue-window
anomalies, cue-reliability targets).

scipy.stats.theilslopes is O(n^2) in time and memory (it forms all
pairwise slopes): on a ~16,000-point daily series this exhausted several
GB of RAM and pegged a CPU core for minutes -- caught when
04_colwell.py's Theil-Sen call on raw daily data hung. Fixed by computing
the Theil-Sen slope on ANNUAL MEANS (n ~40-44 points, the same n used for
the M-axis trend test in lib/trends.py) vs. year, then applying that
per-year rate linearly across the daily series. This keeps "Theil-Sen
slope" as the one detrending method used throughout the pipeline (matching
section 3.4) without the O(n^2) blowup, and is exactly consistent with the
annual-mean trend already reported as the MEAN axis result.
"""
import numpy as np
import pandas as pd
from scipy.stats import theilslopes


def theil_sen_detrend_daily(dates: pd.DatetimeIndex, values: np.ndarray):
    """Returns (detrended_values, slope_per_day, slope_per_year).
    Detrended series keeps the same overall mean level as the input."""
    years = dates.year.to_numpy()
    df = pd.DataFrame({"year": years, "value": values})
    annual_mean = df.groupby("year")["value"].mean().dropna()
    if len(annual_mean) < 4:
        return values, np.nan, np.nan
    slope_per_year, intercept, _, _ = theilslopes(annual_mean.values, annual_mean.index.to_numpy())

    slope_per_day = slope_per_year / 365.25
    day_index = (dates - dates[0]).days.to_numpy().astype(float)
    trend = day_index * slope_per_day
    detrended = values - trend
    detrended = detrended - np.nanmean(detrended) + np.nanmean(values)
    return detrended, slope_per_day, slope_per_year
