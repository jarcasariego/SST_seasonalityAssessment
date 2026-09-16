"""
Residual autocorrelation structure ("environmental colour") on daily
harmonic-fit residuals, per moving 15-year window:
  - lag-1 autocorrelation
  - e-folding decorrelation timescale (first lag at which ACF crosses 1/e,
    linearly interpolated between the bracketing lags)
  - spectral exponent beta from an OLS fit of log10(power) on log10(frequency)
    over a stated band.

Frequency band: residuals already have the annual and semi-annual cycles
removed by the 2-harmonic fit (section 3.1), so no explicit notch is needed
for those peaks in the residual series itself. We fit beta over
periods of 10 days to 2 years (frequency 1/730 to 1/10 cycles/day), which
excludes (a) the very highest frequencies dominated by instrument/
interpolation noise and single-day OI artefacts, and (b) periods longer than
the 15-year window can resolve more than ~7 independent cycles of, keeping
the fit within the band where the periodogram is reasonably well sampled
for a 15-year (~5478-day) window. This choice is logged in decisions.md.
"""
import numpy as np


def lag1_autocorr(resid: np.ndarray) -> float:
    r = resid[np.isfinite(resid)]
    if len(r) < 10:
        return np.nan
    r0 = r - r.mean()
    num = np.sum(r0[1:] * r0[:-1])
    den = np.sum(r0**2)
    return num / den if den > 0 else np.nan


def efolding_timescale(resid: np.ndarray, max_lag: int = 120) -> float:
    """Lag (in days) at which the ACF first crosses 1/e, linear-interpolated."""
    r = resid[np.isfinite(resid)]
    if len(r) < max_lag * 2:
        max_lag = max(5, len(r) // 3)
    r0 = r - r.mean()
    var = np.sum(r0**2)
    if var == 0:
        return np.nan
    acf = np.array([np.sum(r0[lag:] * r0[:-lag] if lag > 0 else r0 * r0) / var
                     for lag in range(0, max_lag + 1)])
    thresh = 1 / np.e
    below = np.where(acf < thresh)[0]
    if len(below) == 0:
        return float(max_lag)  # decorrelation not reached within max_lag
    k = below[0]
    if k == 0:
        return 0.0
    a0, a1 = acf[k - 1], acf[k]
    if a0 == a1:
        return float(k)
    frac = (a0 - thresh) / (a0 - a1)
    return (k - 1) + frac


def spectral_slope(resid: np.ndarray, dt_days: float = 1.0,
                    period_band_days=(10, 730), n_log_bins: int = 20):
    """OLS fit of log10(power) ~ log10(frequency) over the stated period
    band (converted to a frequency band). Returns (beta, R2, n_freqs_used).
    beta is the NEGATIVE of the fitted slope so that beta>0 means power
    decreasing with frequency (reddened / autocorrelated spectrum), matching
    the usual 1/f^beta convention.

    The raw periodogram is averaged into n_log_bins logarithmically-spaced
    frequency bins before fitting. This is standard practice for spectral
    slope estimation (e.g. Percival & Walden 1993): each raw periodogram
    ordinate is itself a chi-square(2)-distributed estimate of the true
    power at that frequency (~100% relative standard error regardless of
    the true spectral shape), so fitting log-log OLS to the UNSMOOTHED
    periodogram is dominated by this per-bin estimation noise, not by the
    actual spectral shape -- confirmed here by inspecting the raw
    periodogram directly (R2 of order 0.01-0.2, scattered log-power values
    with no visible trend at the per-bin level despite a clear -1-ish slope
    once binned). Log-binning (averaging power across ~geometrically
    increasing numbers of raw frequencies per bin) reduces this variance
    the same way Welch's method does, giving an R2 that reflects the
    actual spectral shape rather than periodogram sampling noise.
    """
    r = resid[np.isfinite(resid)]
    n = len(r)
    if n < 30:
        return np.nan, np.nan, 0
    r0 = r - r.mean()
    freqs = np.fft.rfftfreq(n, d=dt_days)
    power = np.abs(np.fft.rfft(r0)) ** 2
    f_lo, f_hi = 1.0 / period_band_days[1], 1.0 / period_band_days[0]
    mask = (freqs >= f_lo) & (freqs <= f_hi) & (freqs > 0) & (power > 0)
    if mask.sum() < 8:
        return np.nan, np.nan, int(mask.sum())
    f_band, p_band = freqs[mask], power[mask]

    log_edges = np.linspace(np.log10(f_lo), np.log10(f_hi), n_log_bins + 1)
    bin_idx = np.digitize(np.log10(f_band), log_edges) - 1
    bin_idx = np.clip(bin_idx, 0, n_log_bins - 1)
    x, y = [], []
    for b in range(n_log_bins):
        in_bin = bin_idx == b
        if in_bin.sum() >= 1:
            x.append(np.mean(np.log10(f_band[in_bin])))
            y.append(np.log10(np.mean(p_band[in_bin])))
    x, y = np.array(x), np.array(y)
    if len(x) < 5:
        return np.nan, np.nan, int(mask.sum())
    slope, intercept = np.polyfit(x, y, 1)
    yhat = slope * x + intercept
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    beta = -slope
    return beta, r2, int(mask.sum())
