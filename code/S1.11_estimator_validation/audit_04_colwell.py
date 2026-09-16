"""
Colwell (1974) predictability P = C + M, computed:
  - on monthly-aggregated SST (raw, i.e. including any warming trend)
  - on monthly-aggregated DETRENDED SST (Theil-Sen slope removed from the
    daily series first, per task section 3.3a: "so that P is not inflated
    or deflated purely by the warming trend")
  - at three state-bin widths: 0.5, 1.0, 2.0 degC (task requires all three
    reported, since P is bin-dependent -- the standard criticism of the
    index, made explicit here rather than picking one bin width)
  - in moving 15-year windows (window step 1 year) to test for change over
    time, for the single-pixel OISST series at each site.

Detrending method: Theil-Sen slope on ANNUAL MEANS vs. year (see
lib.detrend.theil_sen_detrend_daily -- NOT scipy.stats.theilslopes on the
raw ~16,000-point daily series directly, which is O(n^2) and was found to
exhaust several GB of RAM; the annual-mean-based slope is the same
estimator used for the MEAN-axis trend in section 3.4, applied linearly
across the daily series), so the same slope definition is used everywhere
a "detrended" series is required in this pipeline.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.colwell import colwell_PCM, monthly_means  # noqa: E402
from lib.detrend import theil_sen_detrend_daily  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
BIN_WIDTHS = [0.5, 1.0, 2.0]
WINDOW_LEN = 15


def moving_windows(years: np.ndarray, length: int):
    years = np.sort(np.unique(years))
    out = []
    for start in years:
        end = start + length - 1
        if end <= years.max():
            out.append((int(start), int(end)))
    return out


def main():
    daily = pd.read_csv(PROC / "daily_sst.csv", parse_dates=["date"])
    sub = daily[(daily["product"] == "OISST_v2.1") & (daily["extraction"] == "single_pixel")]

    records = []
    for site, g in sub.groupby("site"):
        g = g.sort_values("date").reset_index(drop=True)
        dates = pd.DatetimeIndex(g["date"])
        values = g["sst"].to_numpy()
        detrended, slope_per_day, slope_per_year = theil_sen_detrend_daily(dates, values)

        years_avail = dates.year.unique()
        windows = moving_windows(years_avail, WINDOW_LEN)

        for series_label, series_vals in [("raw", values), ("detrended", detrended)]:
            for (w0, w1) in windows:
                m = (dates.year >= w0) & (dates.year <= w1)
                wy, wm, wv = monthly_means(dates[m], series_vals[m])
                for bw in BIN_WIDTHS:
                    res = colwell_PCM(wv, wm, bin_width=bw)
                    records.append(dict(site=site, window_start=w0, window_end=w1,
                                         window_center=(w0 + w1) / 2, series=series_label,
                                         bin_width=bw, P=res["P"], C=res["C"], M=res["M"],
                                         S_states=res["S"], n_months=res["n_months"]))

    out = pd.DataFrame(records)
    out.to_csv(PROC / "colwell.csv", index=False)
    print("Wrote", PROC / "colwell.csv", "rows:", len(out))
    if len(out):
        print(out.groupby(["series", "bin_width"])["P"].describe())


if __name__ == "__main__":
    main()
