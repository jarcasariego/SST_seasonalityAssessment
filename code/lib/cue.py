"""
Cue reliability rho (Tufto 2000; Reed et al. 2010; Chevin et al. 2010;
Bonamour et al. 2019; Botero et al. 2015).

Cue window: defined by its offset from the site's climatological phase
(fitted annual-maximum DOY from the 2-harmonic climatology, i.e. the
across-all-years mean phase, not a per-year phase), not by fixed calendar
months, so sites with different seasonal timing are treated comparably.
Default offset = 90 days before the climatological peak, width = 30 days
(cue window is [peak_doy - offset - width/2, peak_doy - offset + width/2]),
per the task spec's suggested default; sensitivity analysis varies offset
in {60, 90, 120} and width in {15, 45} (in addition to the 30-day default).

Southern-hemisphere sites: no separate "shift by six months" logic is
needed once the cue window is defined relative to each site's own fitted
climatological peak (as specified above) rather than to fixed calendar
months -- the offset-from-peak definition is hemisphere-agnostic by
construction. This is noted explicitly in decisions.md.

Two targets, both computed on the DETRENDED daily series (Theil-Sen,
consistent with section 3.4):
  - peak MAGNITUDE: annual max of a 7-day rolling mean SST (detrended)
  - peak TIMING: day-of-year of that maximum (circular)

rho = correlation between cue-window-mean SST anomaly and the target,
across years, computed in moving 15-year windows. Magnitude uses Pearson r
(both linear); timing uses circular-linear correlation
(lib.circular / pingouin.circ_corrcl handles the DOY side).
"""
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

from . import circular as circ


def cue_window_bounds(peak_doy: float, offset_days: float, width_days: float, days_in_yr: float = 365.25):
    center = (peak_doy - offset_days) % days_in_yr
    lo = (center - width_days / 2) % days_in_yr
    hi = (center + width_days / 2) % days_in_yr
    return lo, hi


def _doy_in_window(doy: np.ndarray, lo: float, hi: float) -> np.ndarray:
    if lo <= hi:
        return (doy >= lo) & (doy <= hi)
    return (doy >= lo) | (doy <= hi)  # window wraps year boundary


def cue_mean_anomaly_by_year(dates: pd.DatetimeIndex, values: np.ndarray, lo: float, hi: float) -> dict:
    """values: detrended daily SST anomaly (value - climatological mean at that DOY).
    Returns {year: mean cue-window anomaly}."""
    doy = dates.dayofyear.to_numpy().astype(float)
    in_win = _doy_in_window(doy, lo, hi)
    df = pd.DataFrame({"year": dates.year, "value": values, "in_win": in_win})
    out = {}
    for y, grp in df[df["in_win"]].groupby("year"):
        v = grp["value"].dropna()
        if len(v) > 0:
            out[int(y)] = v.mean()
    return out


def target_peak_magnitude_by_year(dates: pd.DatetimeIndex, detrended: np.ndarray, roll_window: int = 7) -> dict:
    s = pd.Series(detrended, index=dates).rolling(roll_window, min_periods=roll_window, center=True).mean()
    out = {}
    for y, grp in s.groupby(s.index.year):
        if grp.notna().sum() > 0:
            out[int(y)] = grp.max()
    return out


def target_peak_timing_by_year(dates: pd.DatetimeIndex, detrended: np.ndarray, roll_window: int = 7) -> dict:
    s = pd.Series(detrended, index=dates).rolling(roll_window, min_periods=roll_window, center=True).mean()
    out = {}
    for y, grp in s.groupby(s.index.year):
        if grp.notna().sum() > 0:
            out[int(y)] = float(grp.idxmax().dayofyear)
    return out


def rho_magnitude(cue_by_year: dict, target_by_year: dict):
    common = sorted(set(cue_by_year) & set(target_by_year))
    if len(common) < 4:
        return np.nan, np.nan, len(common)
    x = np.array([cue_by_year[y] for y in common])
    y = np.array([target_by_year[y] for y in common])
    r, p = pearsonr(x, y)
    return r, p, len(common)


def rho_timing(cue_by_year: dict, target_doy_by_year: dict):
    common = sorted(set(cue_by_year) & set(target_doy_by_year))
    if len(common) < 4:
        return np.nan, np.nan, len(common)
    x = np.array([cue_by_year[y] for y in common])
    doy = np.array([target_doy_by_year[y] for y in common])
    years_dummy = np.array(common, dtype=float)  # only used for leap-year-aware angle conv.
    ang = circ.doy_to_angle(doy, years_dummy)
    import pingouin as pg
    r, p = pg.circ_corrcl(ang, x)
    return r, p, len(common)
