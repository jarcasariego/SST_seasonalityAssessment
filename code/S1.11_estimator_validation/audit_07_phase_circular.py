"""
Circular statistics on phase (task 3.2): per site, circular mean phase and
mean resultant length R across years; circular-linear correlation of phase
vs. year with a >=10000-permutation test; circular mean phase for the
first and last 15-year blocks with a bootstrap CI on the (circular)
difference.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.circular import circular_mean_doy, circular_linear_trend_test  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
N_PERM = 10000
N_BOOT = 5000
SEED = 777


def circ_diff_doy(doy_a, doy_b, days=365.25):
    """Signed circular difference (a - b) in days, in (-days/2, days/2]."""
    d = (doy_a - doy_b + days / 2) % days - days / 2
    return d


def main():
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    fits_ok = fits[(fits["product"] == "OISST_v2.1") & (fits["extraction"] == "single_pixel") &
                    (~fits["excluded_low_coverage"])].dropna(subset=["phase_doy"])

    rows = []
    rng_global = np.random.default_rng(SEED)

    for site, g in fits_ok.groupby("site"):
        g = g.sort_values("year")
        years = g["year"].to_numpy()
        doy = g["phase_doy"].to_numpy()

        mean_doy, R = circular_mean_doy(doy, years)
        r_cl, p_perm, n_perm = circular_linear_trend_test(doy, years, n_perm=N_PERM, seed=SEED)

        y_sorted = np.sort(years)
        first_years = y_sorted[:15]
        last_years = y_sorted[-15:]
        first_mask = np.isin(years, first_years)
        last_mask = np.isin(years, last_years)

        if first_mask.sum() >= 5 and last_mask.sum() >= 5:
            mean_doy_first, R_first = circular_mean_doy(doy[first_mask], years[first_mask])
            mean_doy_last, R_last = circular_mean_doy(doy[last_mask], years[last_mask])
            obs_diff = circ_diff_doy(mean_doy_last, mean_doy_first)

            doy_first, doy_last = doy[first_mask], doy[last_mask]
            yrs_first, yrs_last = years[first_mask], years[last_mask]
            boot_diffs = np.empty(N_BOOT)
            rng = np.random.default_rng(SEED)
            for i in range(N_BOOT):
                bf = rng.integers(0, len(doy_first), len(doy_first))
                bl = rng.integers(0, len(doy_last), len(doy_last))
                md_f, _ = circular_mean_doy(doy_first[bf], yrs_first[bf])
                md_l, _ = circular_mean_doy(doy_last[bl], yrs_last[bl])
                boot_diffs[i] = circ_diff_doy(md_l, md_f)
            ci_lo, ci_hi = np.percentile(boot_diffs, [2.5, 97.5])
        else:
            mean_doy_first = mean_doy_last = obs_diff = ci_lo = ci_hi = np.nan
            R_first = R_last = np.nan

        rows.append(dict(
            site=site, n_years=len(years),
            circular_mean_phase_doy=mean_doy, mean_resultant_length_R=R,
            circ_linear_r=r_cl, circ_linear_p_permutation=p_perm, n_permutations=n_perm,
            mean_phase_doy_first15=mean_doy_first, R_first15=R_first,
            mean_phase_doy_last15=mean_doy_last, R_last15=R_last,
            phase_shift_last_minus_first_days=obs_diff,
            phase_shift_ci_lo=ci_lo, phase_shift_ci_hi=ci_hi,
        ))

    out = pd.DataFrame(rows)
    out.to_csv(PROC / "phase_circular.csv", index=False)
    print("Wrote", PROC / "phase_circular.csv", "rows:", len(out))
    print(out.to_string())


if __name__ == "__main__":
    main()
