"""
Calendar/time helpers with explicit leap-year handling, per the task spec:
fractional year t = (DOY - 0.5) / days_in_year, NOT DOY/365 for all years.
"""
import calendar

import numpy as np
import pandas as pd


def days_in_year(year: int) -> int:
    return 366 if calendar.isleap(year) else 365


def fractional_year(dates: pd.DatetimeIndex) -> np.ndarray:
    """t in [0,1): (DOY - 0.5) / days_in_year(year), DOY 1-indexed, leap-year aware."""
    doy = dates.dayofyear.to_numpy()
    dy = np.array([days_in_year(int(y)) for y in dates.year], dtype=float)
    return (doy - 0.5) / dy


def find_gaps(dates: pd.DatetimeIndex, expected_freq="D"):
    """Return list of (gap_start, gap_end, n_missing_days) for missing calendar days."""
    if len(dates) == 0:
        return []
    full_range = pd.date_range(dates.min(), dates.max(), freq=expected_freq)
    missing = full_range.difference(dates)
    if len(missing) == 0:
        return []
    gaps = []
    missing_sorted = missing.sort_values()
    start = prev = missing_sorted[0]
    for d in missing_sorted[1:]:
        if (d - prev).days == 1:
            prev = d
        else:
            gaps.append((start, prev, (prev - start).days + 1))
            start = prev = d
    gaps.append((start, prev, (prev - start).days + 1))
    return gaps
