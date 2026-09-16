"""
Table S2 needs `daylength_roc_at_peak` (rate of change of daylength,
evaluated at each site's own climatological thermal peak date) -- distinct
from `daylength_roc_max` (photoperiod_02's max_rate_min_per_day, evaluated
at the equinoxes), because a site peaking near a solstice sits where
daylength is momentarily flat while a site peaking nearer an equinox sits
where it changes fastest (S1.5).

This column was never computed anywhere in the existing pipeline (checked
before writing this). Reuses lib.photoperiod.daylength_hours unmodified
(already validated in photoperiod_01_validation.csv) and the identical
finite-difference convention 02_photoperiod_amplitude.py already uses for
max_rate_min_per_day, just evaluated at each site's own peak day instead
of at the day of maximum rate.

Reads extension/axes81/tables/axes81_1c_levels.csv (mean_phase_doy, the
harmonic-fit circular mean peak day -- the same "climatological thermal
peak date" used throughout, per S1.4/S1.5) and
extension/axes81/photoperiod/tables/photoperiod_02_per_site_amplitude.csv
(pixel_lat, for the daylength model).
Writes extension/axes81/photoperiod/tables/photoperiod_02e_rate_at_peak.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.photoperiod import daylength_hours  # noqa: E402

AX = ROOT / "extension" / "axes81" / "tables"
PP = ROOT / "extension" / "axes81" / "photoperiod" / "tables"
DOY = np.arange(1, 366)


def rate_at_peak(lat, peak_doy):
    dl = daylength_hours(DOY, lat)
    diffs_min_per_day = np.diff(dl) * 60  # diffs_min_per_day[k] = dl[k+1]-dl[k], keyed to DOY[1:][k] (2..365)
    # nearest available finite-difference day to the (possibly fractional) circular-mean peak day
    peak_doy_int = int(round(peak_doy))
    peak_doy_int = min(max(peak_doy_int, 2), 365)
    idx = peak_doy_int - 2  # index into diffs_min_per_day / DOY[1:]
    return abs(diffs_min_per_day[idx]), DOY[1:][idx]


def main():
    levels = pd.read_csv(AX / "axes81_1c_levels.csv")[["site_id", "region", "pixel_lat", "mean_phase_doy"]]
    amp = pd.read_csv(PP / "photoperiod_02_per_site_amplitude.csv")[["site_id", "max_rate_min_per_day"]]

    rows = []
    for row in levels.itertuples():
        rate, used_doy = rate_at_peak(row.pixel_lat, row.mean_phase_doy)
        rows.append(dict(site_id=row.site_id, region=row.region, pixel_lat=row.pixel_lat,
                          mean_phase_doy=row.mean_phase_doy, doy_used=used_doy,
                          daylength_roc_at_peak_min_per_day=rate))
    df = pd.DataFrame(rows).merge(amp, on="site_id")
    df.to_csv(PP / "photoperiod_02e_rate_at_peak.csv", index=False)

    print(f"n sites = {len(df)}")
    print(df[["daylength_roc_at_peak_min_per_day", "max_rate_min_per_day"]].describe().round(3).to_string())
    # sanity: rate-at-peak must never exceed the equinox maximum rate at the same site
    bad = df[df.daylength_roc_at_peak_min_per_day > df.max_rate_min_per_day + 1e-6]
    print(f"\nsites where rate-at-peak exceeds that site's own max rate (should be 0): {len(bad)}")
    print(f"median rate-at-peak / max-rate ratio: {(df.daylength_roc_at_peak_min_per_day / df.max_rate_min_per_day).median():.3f}")
    print("Wrote", PP / "photoperiod_02e_rate_at_peak.csv")


if __name__ == "__main__":
    main()
