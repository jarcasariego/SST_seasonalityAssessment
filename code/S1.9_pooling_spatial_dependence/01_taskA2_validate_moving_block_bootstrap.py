"""
Extension Task A2, validation step: lib.bootstrap.moving_block_bootstrap_ci
is confirmed dead code (audit Task 6e -- defined, never called anywhere in
src/). Before using it for anything real, validate it against a synthetic
AR(1) series with a KNOWN true lag-1 autocorrelation, alongside the
year-level case-resampling method the audit's Task 3c actually used, on the
SAME synthetic data, so both methods are compared on equal footing with a
ground truth available.

Design: generate ONE long AR(1) series (phi known, length matching a real
15-year block, ~5475 days = 15*365) per replicate. Partition it into 15
365-day "years" (mimicking resid_by_year's structure) for the year-resample
method (audit/scripts/07_task3_block_comparison.py's own
lag1_stat_factory logic, reused verbatim). Apply lib.bootstrap.
moving_block_bootstrap_ci directly to the full concatenated series, with
block_len set from lib.spectral.efolding_timescale() computed ON THAT
SAME SYNTHETIC SERIES (not the true theoretical value -- matching how it
would actually be used on real data, where the true decorrelation time is
unknown and must be estimated).

Two phi values bracketing the real observed early/late lag1_ac range
(~0.85, ~0.93) are tested, N_REPS replicates each, reporting empirical
95%-CI coverage (fraction of replicates where the true phi falls inside
the CI -- should be close to 0.95 for a well-calibrated CI) and mean bias
(mean bootstrap distribution center minus true phi) for BOTH methods.

Writes extension/tables/taskA2_bootstrap_validation.csv.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.spectral import lag1_autocorr, efolding_timescale  # noqa: E402
from lib.bootstrap import moving_block_bootstrap_ci  # noqa: E402

OUT = ROOT / "extension" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

N_YEARS = 15
DAYS_PER_YEAR = 365
N = N_YEARS * DAYS_PER_YEAR
N_REPS = 200
N_BOOT_VALIDATION = 1000  # reduced from 5000 purely for the 200-replicate coverage sweep; final real-data CIs use 5000


def make_ar1(rng, n, phi, sigma=1.0):
    eps = rng.normal(0, sigma, size=n)
    x = np.empty(n)
    x[0] = eps[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + eps[i]
    return x


def year_resample_ci(series_by_year, n_boot, seed):
    """Reimplements audit/scripts/07_task3_block_comparison.py's
    lag1_stat_factory + bootstrap loop verbatim (same logic, same
    lib.spectral.lag1_autocorr call), applied here to synthetic data."""
    years = np.array(sorted(series_by_year.keys()))
    n = len(years)

    def stat(years_sample):
        segs = [series_by_year[y] for y in years_sample if y in series_by_year]
        if len(segs) < 4:
            return np.nan
        return lag1_autocorr(np.concatenate(segs))

    point = stat(years)
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boot[i] = stat(years[idx])
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return point, lo, hi, boot


def main():
    rows = []
    for phi_true in [0.85, 0.93]:
        t0 = time.time()
        n_cover_year = n_cover_block = 0
        biases_year, biases_block, widths_year, widths_block = [], [], [], []
        block_lens_used = []

        for rep in range(N_REPS):
            rng = np.random.default_rng(5000 + rep + int(phi_true * 1000))
            series = make_ar1(rng, N, phi_true)
            series_by_year = {y: series[y * DAYS_PER_YEAR:(y + 1) * DAYS_PER_YEAR] for y in range(N_YEARS)}

            p_y, lo_y, hi_y, boot_y = year_resample_ci(series_by_year, N_BOOT_VALIDATION, seed=rep)
            cover_y = lo_y <= phi_true <= hi_y
            n_cover_year += cover_y
            biases_year.append(np.nanmean(boot_y) - phi_true)
            widths_year.append(hi_y - lo_y)

            efold = efolding_timescale(series)
            block_len = max(5, int(round(efold)))
            block_lens_used.append(block_len)
            p_b, lo_b, hi_b, boot_b = moving_block_bootstrap_ci(series, lag1_autocorr, block_len=block_len,
                                                                  n_boot=N_BOOT_VALIDATION, seed=rep)
            cover_b = lo_b <= phi_true <= hi_b
            n_cover_block += cover_b
            biases_block.append(np.nanmean(boot_b) - phi_true)
            widths_block.append(hi_b - lo_b)

        coverage_year = n_cover_year / N_REPS
        coverage_block = n_cover_block / N_REPS
        print(f"phi_true={phi_true}: "
              f"year-resample coverage={coverage_year:.3f} (nominal 0.95), mean bias={np.mean(biases_year):+.4f}, mean width={np.mean(widths_year):.4f}  |  "
              f"moving-block coverage={coverage_block:.3f}, mean bias={np.mean(biases_block):+.4f}, mean width={np.mean(widths_block):.4f}, "
              f"mean block_len used={np.mean(block_lens_used):.1f} days  ({time.time()-t0:.1f}s)")

        rows.append(dict(phi_true=phi_true, method="year_resample", n_reps=N_REPS,
                          coverage_95ci=coverage_year, mean_bias=np.mean(biases_year),
                          mean_ci_width=np.mean(widths_year)))
        rows.append(dict(phi_true=phi_true, method="moving_block", n_reps=N_REPS,
                          coverage_95ci=coverage_block, mean_bias=np.mean(biases_block),
                          mean_ci_width=np.mean(widths_block),
                          mean_block_len_days=np.mean(block_lens_used)))

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "taskA2_bootstrap_validation.csv", index=False)
    print("\nWrote", OUT / "taskA2_bootstrap_validation.csv")

    print("\n=== Verdict ===")
    for method in ["year_resample", "moving_block"]:
        sub = out[out.method == method]
        ok = ((sub.coverage_95ci >= 0.90) & (sub.coverage_95ci <= 0.99)).all()
        print(f"{method}: coverage in [{sub.coverage_95ci.min():.3f}, {sub.coverage_95ci.max():.3f}] "
              f"-> {'ACCEPTABLE (close to nominal 0.95)' if ok else 'FLAG -- coverage far from nominal 0.95'}")


if __name__ == "__main__":
    main()
