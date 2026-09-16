"""
Bootstrap utilities.

Two kinds of resampling are used across the pipeline, per the task spec:

1. Year-level metrics (e.g. per-site-year M, A1, P, lag-1 AC already reduced
   to one value per year): resample YEARS with replacement, n_boot >= 5000.
   This is a standard case-resampling bootstrap; valid because each
   site-year's derived metric is treated as one (roughly) exchangeable unit
   once the within-year daily autocorrelation has already been absorbed into
   the year-level statistic.

2. Any daily-resolution quantity used directly in a CI (e.g. the daily
   climatology envelope in Panel A): moving-block bootstrap with block
   length set from the residual decorrelation timescale (lib.spectral.
   efolding_timescale) for the site/window in question, floored at 5 days.
   Blocks are drawn with replacement and concatenated to the original
   series length (with the final block truncated if needed).

Seed is fixed and recorded by every caller for reproducibility.
"""
import numpy as np


def bootstrap_ci_years(values_by_year: dict, statistic, n_boot: int = 5000,
                        seed: int = 0, alpha: float = 0.05):
    """values_by_year: {year: value}. statistic: fn(array of values) -> float.
    Resamples years with replacement. Returns (point_estimate, ci_lo, ci_hi, boot_dist)."""
    years = np.array(sorted(values_by_year.keys()))
    vals = np.array([values_by_year[y] for y in years])
    point = statistic(vals)
    rng = np.random.default_rng(seed)
    n = len(vals)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boot[i] = statistic(vals[idx])
    lo, hi = np.nanpercentile(boot, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, lo, hi, boot


def moving_block_bootstrap_indices(n: int, block_len: int, rng: np.random.Generator) -> np.ndarray:
    block_len = max(1, int(block_len))
    n_blocks = int(np.ceil(n / block_len))
    starts = rng.integers(0, max(1, n - block_len + 1), size=n_blocks)
    idx = np.concatenate([np.arange(s, s + block_len) for s in starts])
    return idx[:n]


def moving_block_bootstrap_ci(series: np.ndarray, statistic, block_len: int,
                               n_boot: int = 2000, seed: int = 0, alpha: float = 0.05):
    series = np.asarray(series)
    n = len(series)
    point = statistic(series)
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = moving_block_bootstrap_indices(n, block_len, rng)
        idx = np.clip(idx, 0, n - 1)
        boot[i] = statistic(series[idx])
    lo, hi = np.nanpercentile(boot, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, lo, hi, boot
