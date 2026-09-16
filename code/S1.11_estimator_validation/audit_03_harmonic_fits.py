"""
Per site-year two-harmonic fit (task section 3.1): M, A1, phase (DOY of
fitted annual max), R2, and daily residuals (retained for predictability
metrics in later scripts). Also runs the 1-vs-2-vs-3-harmonic AIC
comparison used to justify the two-harmonic choice, on every site (cheap
enough to do for all 9 rather than "a subset" as the spec's minimum ask).

Low-coverage site-years (flagged in data/processed/gap_report.json) are
excluded from the fit and reported as excluded, not silently dropped.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.harmonics import fit_harmonic, aic_for_n_harmonics  # noqa: E402
from lib.timeutils import fractional_year  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
MIN_VALID_DAYS_PER_YEAR = 350


def main():
    daily = pd.read_csv(PROC / "daily_sst.csv", parse_dates=["date"])
    with open(PROC / "gap_report.json") as f:
        gap_reports = json.load(f)

    results = []
    resid_records = []
    aic_records = []

    groups = daily.groupby(["site", "product", "extraction"])
    for (site, product, extraction), g in groups:
        label = f"{product.replace('_v2.1','').replace('_v3.1','')}_{site}_{'singlepixel' if extraction=='single_pixel' else '3x3mean'}"
        rep = gap_reports.get(label)
        low_cov_years = set(rep["low_coverage_years_excluded_from_harmonic_fit"]) if rep else set()

        g = g.sort_values("date")
        for year, gy in g.groupby(g["date"].dt.year):
            if year in low_cov_years:
                results.append(dict(site=site, product=product, extraction=extraction, year=int(year),
                                     M=np.nan, A1=np.nan, phase_doy=np.nan, R2=np.nan, n_obs=0,
                                     excluded_low_coverage=True))
                continue
            t = fractional_year(pd.DatetimeIndex(gy["date"]))
            y = gy["sst"].to_numpy()
            if np.isfinite(y).sum() < MIN_VALID_DAYS_PER_YEAR:
                results.append(dict(site=site, product=product, extraction=extraction, year=int(year),
                                     M=np.nan, A1=np.nan, phase_doy=np.nan, R2=np.nan,
                                     n_obs=int(np.isfinite(y).sum()), excluded_low_coverage=True))
                continue
            fit = fit_harmonic(t, y, n_harmonics=2)
            results.append(dict(site=site, product=product, extraction=extraction, year=int(year),
                                 M=fit["M"], A1=fit["harmonics"][1]["A"], phase_doy=fit["harmonics"][1]["doy_max"],
                                 R2=fit["R2"], n_obs=fit["n_obs"], excluded_low_coverage=False))
            for d, r in zip(gy["date"], fit["resid"]):
                resid_records.append(dict(site=site, product=product, extraction=extraction, date=d, resid=r))

            if extraction == "single_pixel" and product == "OISST_v2.1":
                for k in (1, 2, 3):
                    aic = aic_for_n_harmonics(t, y, k)
                    aic_records.append(dict(site=site, year=int(year), n_harmonics=k, aic=aic))

    results_df = pd.DataFrame(results)
    resid_df = pd.DataFrame(resid_records)
    aic_df = pd.DataFrame(aic_records)

    results_df.to_csv(PROC / "harmonic_fits.csv", index=False)
    resid_df.to_csv(PROC / "harmonic_residuals.csv", index=False)
    aic_df.to_csv(PROC / "harmonic_order_aic.csv", index=False)

    print("Wrote", PROC / "harmonic_fits.csv", "rows:", len(results_df))
    print("Wrote", PROC / "harmonic_residuals.csv", "rows:", len(resid_df))
    print("Wrote", PROC / "harmonic_order_aic.csv", "rows:", len(aic_df))

    if len(aic_df):
        summary = aic_df.groupby("n_harmonics")["aic"].agg(["mean", "median", "std", "count"])
        print("\nAIC by harmonic order (across all site-years, single-pixel OISST):")
        print(summary)


if __name__ == "__main__":
    main()
