"""
Harmonic decomposition of daily SST per site-year:
  SST(t) = M + A1*cos(2*pi*t - phi1) + A2*cos(4*pi*t - phi2) + eps(t)
fit as OLS on SST ~ 1 + cos(2*pi*t) + sin(2*pi*t) + cos(4*pi*t) + sin(4*pi*t).

t is the fractional year from lib.timeutils.fractional_year (leap-year aware).
Residuals are autocorrelated (daily SST); OLS point estimates remain unbiased,
so we use OLS for the fit itself and rely on the bootstrap (lib.bootstrap)
for all uncertainty, per the task spec.
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm


def design_matrix(t: np.ndarray, n_harmonics: int) -> np.ndarray:
    cols = [np.ones_like(t)]
    for k in range(1, n_harmonics + 1):
        cols.append(np.cos(2 * np.pi * k * t))
        cols.append(np.sin(2 * np.pi * k * t))
    return np.column_stack(cols)


def fit_harmonic(t: np.ndarray, y: np.ndarray, n_harmonics: int = 2):
    """OLS fit; returns dict with mean, per-harmonic amplitude/phase (day-of-year
    of maximum, using 365.25 as a nominal-year length purely for phase->DOY
    display; harmonics are inherently unaware of leap years within a single
    year fit), R2, residuals, and raw params."""
    X = design_matrix(t, n_harmonics)
    mask = np.isfinite(y)
    model = sm.OLS(y[mask], X[mask]).fit()
    params = model.params
    M = params[0]
    harmonics = {}
    for k in range(1, n_harmonics + 1):
        b_cos = params[1 + 2 * (k - 1)]
        b_sin = params[2 + 2 * (k - 1)]
        A = np.sqrt(b_cos**2 + b_sin**2)
        # SST(t) ~ M + A*cos(2*pi*k*t - phi) with phi = atan2(b_sin, b_cos)
        # (since A*cos(x-phi) = A*cos(phi)*cos(x) + A*sin(phi)*sin(x))
        phi = np.arctan2(b_sin, b_cos)
        t_max = (phi / (2 * np.pi * k)) % (1.0 / k)
        doy_max = t_max * 365.25 + 0.5
        harmonics[k] = dict(A=A, phi=phi, doy_max=doy_max, b_cos=b_cos, b_sin=b_sin)
    resid = np.full_like(y, np.nan, dtype=float)
    resid[mask] = model.resid
    yhat = np.full_like(y, np.nan, dtype=float)
    yhat[mask] = model.fittedvalues
    return dict(M=M, harmonics=harmonics, R2=model.rsquared, resid=resid,
                fitted=yhat, n_obs=int(mask.sum()), params=params.to_numpy() if hasattr(params, "to_numpy") else np.asarray(params))


def aic_for_n_harmonics(t: np.ndarray, y: np.ndarray, n_harmonics: int) -> float:
    X = design_matrix(t, n_harmonics)
    mask = np.isfinite(y)
    model = sm.OLS(y[mask], X[mask]).fit()
    return model.aic
