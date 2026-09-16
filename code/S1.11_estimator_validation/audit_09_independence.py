"""
Independence-of-axes diagnostics (task 3.5): builds a site x year table of
M, A1, phase (sin/cos), and predictability metrics; computes the pairwise
correlation matrix and VIFs across sites-and-years pooled, and separately
within each site across years (to distinguish "sites differ systematically"
from "the axes covary within a site's own trajectory").
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.independence import build_axis_table, correlation_matrix, vif_table  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"

LINEAR_COLS = ["M", "A1", "phase_sin", "phase_cos", "colwell_P_1p0_detrended", "lag1_ac"]


def main():
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    fits_ok = fits[(fits["product"] == "OISST_v2.1") & (fits["extraction"] == "single_pixel") &
                    (~fits["excluded_low_coverage"])].copy()

    colwell = pd.read_csv(PROC / "colwell.csv")
    cw = colwell[(colwell["series"] == "detrended") & (colwell["bin_width"] == 1.0)].copy()
    # map each year to the P value of the moving window whose window_end == year
    # (i.e. the most recent window ending at that year), a reasonable one-P-per-year
    # assignment for joining onto the per-year axis table.
    cw_by_year = cw.rename(columns={"window_end": "year"})[["site", "year", "P"]].rename(columns={"P": "colwell_P_1p0_detrended"})

    spectral = pd.read_csv(PROC / "spectral.csv")
    sp_by_year = spectral.rename(columns={"window_end": "year"})[["site", "year", "lag1_ac"]]

    records = fits_ok.rename(columns={"phase_doy": "phase_doy"})[["site", "year", "M", "A1", "phase_doy"]].to_dict("records")
    df = build_axis_table(records)
    df = df.merge(cw_by_year, on=["site", "year"], how="left")
    df = df.merge(sp_by_year, on=["site", "year"], how="left")

    corr_pooled = correlation_matrix(df, LINEAR_COLS)
    corr_pooled.to_csv(PROC / "independence_correlation_pooled.csv")

    vif_pooled = vif_table(df, LINEAR_COLS)
    vif_pooled.to_csv(PROC / "independence_vif_pooled.csv", index=False)

    within_site_corrs = {}
    for site, g in df.groupby("site"):
        if g[LINEAR_COLS].dropna().shape[0] >= 8:
            within_site_corrs[site] = correlation_matrix(g, LINEAR_COLS)
    if within_site_corrs:
        mean_within = sum(within_site_corrs.values()) / len(within_site_corrs)
        mean_within.to_csv(PROC / "independence_correlation_within_site_mean.csv")

    print("Wrote independence diagnostics to", PROC)
    print("\nPooled (across sites & years) correlation matrix:")
    print(corr_pooled.round(3))
    print("\nPooled VIFs:")
    print(vif_pooled)
    if within_site_corrs:
        print(f"\nMean within-site correlation matrix (n sites with enough data: {len(within_site_corrs)}):")
        print(mean_within.round(3))


if __name__ == "__main__":
    main()
