"""
Trend detection for annual (or moving-window) metric series.

Uses pymannkendall for both:
  - original_test: uncorrected Mann-Kendall + Theil-Sen slope
  - hamed_rao_modification_test: Hamed & Rao (1998) "A modified Mann-Kendall
    trend test for autocorrelated data", J. Hydrology 204:182-196 --
    prewhitens using the effective sample size correction for lag-1 (and
    higher) autocorrelation in the ranks, so the corrected p-value accounts
    for serial dependence in the annual metric series (which is expected,
    since consecutive years of the same site share ocean-state persistence).
Both raw and Hamed-Rao-corrected p-values are reported, per spec, so the
effect of the correction is visible rather than hidden.

Benjamini-Hochberg FDR control (statsmodels.stats.multitest.multipletests,
method='fdr_bh') is applied across the full family of site x metric trend
tests assembled by the calling script; see decisions.md for what is in that
family.
"""
import numpy as np
import pymannkendall as mk
from scipy.stats import theilslopes
from statsmodels.stats.multitest import multipletests


def slope_bootstrap_ci(years: np.ndarray, values: np.ndarray, n_boot: int = 5000,
                        seed: int = 0, alpha: float = 0.05):
    """Bootstrap CI on the Theil-Sen slope by resampling (year, value) pairs
    with replacement (year-level case resampling, n_boot>=5000 per spec)
    and refitting scipy.stats.theilslopes on each resample."""
    years = np.asarray(years, dtype=float)
    values = np.asarray(values, dtype=float)
    n = len(values)
    if n < 4:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    boot_slopes = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yv, xv = values[idx], years[idx]
        if len(np.unique(xv)) < 2:
            boot_slopes[i] = np.nan
            continue
        s, *_ = theilslopes(yv, xv)
        boot_slopes[i] = s
    lo, hi = np.nanpercentile(boot_slopes, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return lo, hi


def trend_test(years: np.ndarray, values: np.ndarray, n_boot: int = 5000, seed: int = 0):
    years = np.asarray(years)
    values = np.asarray(values, dtype=float)
    mask = np.isfinite(values)
    years, values = years[mask], values[mask]
    if len(values) < 4:
        return dict(slope=np.nan, intercept=np.nan, slope_ci_lo=np.nan, slope_ci_hi=np.nan,
                     p_raw=np.nan, p_corrected=np.nan,
                     trend_raw="insufficient data", n=len(values), years_span=np.nan)

    raw = mk.original_test(values)
    try:
        corrected = mk.hamed_rao_modification_test(values)
        p_corr = corrected.p
    except Exception:
        p_corr = np.nan

    ci_lo, ci_hi = slope_bootstrap_ci(years, values, n_boot=n_boot, seed=seed)

    return dict(
        slope=raw.slope, intercept=raw.intercept,
        slope_ci_lo=ci_lo, slope_ci_hi=ci_hi,
        p_raw=raw.p, p_corrected=p_corr,
        trend_raw=raw.trend, n=len(values),
        years_span=(int(years.min()), int(years.max())),
    )


def apply_fdr(pvalues: list, alpha: float = 0.05):
    """Returns (reject_bool_array, p_adjusted_array) via Benjamini-Hochberg."""
    pvalues = np.asarray(pvalues, dtype=float)
    valid = np.isfinite(pvalues)
    reject = np.full(pvalues.shape, False)
    p_adj = np.full(pvalues.shape, np.nan)
    if valid.sum() == 0:
        return reject, p_adj
    rej_v, p_adj_v, _, _ = multipletests(pvalues[valid], alpha=alpha, method="fdr_bh")
    reject[valid] = rej_v
    p_adj[valid] = p_adj_v
    return reject, p_adj
