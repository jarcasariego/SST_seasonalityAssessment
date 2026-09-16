"""
Circular statistics for phase (day-of-year of thermal maximum).

Uses astropy.stats for circular mean/variance (circmean, circvar) and
pingouin for circular-linear correlation (circ_corrcl, Jammalamadaka &
SenGupta 2001 formulation) and circular-circular correlation (circ_corrcc).
Package + function pinned here; versions recorded in environment.yml.

DOY is converted to radians via angle = 2*pi*(doy-0.5)/days_in_year(year),
consistent with the fractional-year convention used for the harmonic fit
(lib.timeutils.fractional_year), so a phase estimate and its underlying t
are on the same footing.
"""
import numpy as np
import pandas as pd
import pingouin as pg
from astropy import units as u
from astropy.stats import circmean, circvar

from .timeutils import days_in_year


def doy_to_angle(doy: np.ndarray, years: np.ndarray) -> np.ndarray:
    dy = np.array([days_in_year(int(y)) for y in years], dtype=float)
    return 2 * np.pi * (doy - 0.5) / dy


def angle_to_doy(angle: np.ndarray, days_per_year: float = 365.25) -> np.ndarray:
    a = np.mod(angle, 2 * np.pi)
    return a / (2 * np.pi) * days_per_year + 0.5


def circular_mean_doy(doy: np.ndarray, years: np.ndarray):
    """Circular mean phase (returned as DOY on a 365.25-day nominal year) and
    mean resultant length R (1 = perfectly consistent timing, 0 = uniform)."""
    ang = doy_to_angle(np.asarray(doy), np.asarray(years))
    mean_ang = circmean(ang * u.rad).value
    var = circvar(ang * u.rad).value  # circular variance = 1 - R
    R = 1 - var
    mean_doy = angle_to_doy(mean_ang)
    return mean_doy, R


def circular_linear_trend_test(doy: np.ndarray, years: np.ndarray, n_perm: int = 10000, seed: int = 0):
    """Circular-linear correlation (Jammalamadaka-SenGupta, via pingouin
    circ_corrcl) between phase and year, with a permutation test (year
    labels shuffled) since the built-in parametric test assumes
    independence, which daily-SST-derived annual phase estimates violate.
    Returns (r_cl, p_perm, n_perm_used)."""
    ang = doy_to_angle(np.asarray(doy), np.asarray(years))
    years = np.asarray(years, dtype=float)
    r_obs, _ = pg.circ_corrcl(ang, years)
    rng = np.random.default_rng(seed)
    n = len(years)
    perm_r = np.empty(n_perm)
    for i in range(n_perm):
        yp = rng.permutation(years)
        perm_r[i], _ = pg.circ_corrcl(ang, yp)
    p_perm = (np.sum(perm_r >= r_obs) + 1) / (n_perm + 1)
    return r_obs, p_perm, n_perm
