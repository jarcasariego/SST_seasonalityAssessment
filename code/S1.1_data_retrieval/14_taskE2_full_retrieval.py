"""
Task E2: full staged bulk retrieval, 1982-2025, for all 81 sites (72 new
WCMC-selected + 9 original). Direct NCEI daily global-file downloads (NOT
scattered PSL THREDDS point queries -- Task 1 established ERDDAP silently
drops days on long time-span queries, and Task 2 found THREDDS point
queries scatter-timeout; a sequential whole-file GET per day, as
benchmarked in Task B1, avoids both failure modes). One year at a time:
download each day's global file, extract all 81 sites' pixel values,
append to that year's per-site CSV, delete the raw global file
immediately, checkpoint (write progress file) after each year, move to
the next year. Peak disk stays at most a few files' worth (~5MB), never
the full ~26GB the complete set of daily files would occupy if kept.

Per the user's explicit instruction, this runs to completion regardless
of B1's measured full-run time estimate relative to the original 5-hour
guideline.

Uses a requests.Session (connection reuse) for efficiency -- not used in
the B1 benchmark itself (which deliberately measured the more conservative
non-reused-connection case), but a legitimate, standard optimization for
the real bulk run.

Per-site-year day-count completeness verification (same convention Task 2
used): any site-year below 99% valid-day coverage is flagged explicitly in
the output, not silently included as if complete.

Checkpointing: if interrupted and restarted, already-completed years
(tracked in extension/data/e2_checkpoint.json) are skipped, not
re-downloaded.

Writes extension/data/oisst_site_daily_full/{year}.csv (one file per
year, all sites), extension/data/e2_checkpoint.json,
extension/tables/taskE2_coverage_report.csv.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import netCDF4 as nc

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "extension" / "tables"
DATA = ROOT / "extension" / "data"
YEAR_DIR = DATA / "oisst_site_daily_full"
YEAR_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR = DATA / "_tmp_global_files"
TMP_DIR.mkdir(parents=True, exist_ok=True)
CHECKPOINT_PATH = DATA / "e2_checkpoint.json"

BASE_URL = "https://www.ncei.noaa.gov/data/sea-surface-temperature-optimum-interpolation/v2.1/access/avhrr/{yyyymm}/oisst-avhrr-v02r01.{yyyymmdd}.nc"
FIRST_YEAR, LAST_YEAR = 1982, 2025


def latlon_to_idx(lat, lon_0360):
    lat_idx = int(round((lat + 89.875) / 0.25))
    lon_idx = int(round((lon_0360 - 0.125) / 0.25)) % 1440
    return lat_idx, lon_idx


def load_checkpoint():
    if CHECKPOINT_PATH.exists():
        return json.loads(CHECKPOINT_PATH.read_text())
    return dict(completed_years=[])


def save_checkpoint(cp):
    CHECKPOINT_PATH.write_text(json.dumps(cp, indent=2))


def main():
    sites = pd.read_csv(TAB / "taskE1_site_selection.csv")
    site_idx = {row.site_id: latlon_to_idx(row.pixel_lat, row.pixel_lon) for row in sites.itertuples()}
    print(f"Retrieving {len(site_idx)} sites, years {FIRST_YEAR}-{LAST_YEAR}")

    cp = load_checkpoint()
    completed = set(cp["completed_years"])
    session = requests.Session()

    t_run_start = time.time()
    coverage_rows = []

    for year in range(FIRST_YEAR, LAST_YEAR + 1):
        year_csv = YEAR_DIR / f"{year}.csv"
        if year in completed and year_csv.exists():
            print(f"[skip, checkpointed] {year}")
            continue

        t0 = time.time()
        dates = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D")
        expected_days = len(dates)
        rows = []
        n_fetched = 0

        for d in dates:
            yyyymm = d.strftime("%Y%m")
            yyyymmdd = d.strftime("%Y%m%d")
            url = BASE_URL.format(yyyymm=yyyymm, yyyymmdd=yyyymmdd)
            fpath = TMP_DIR / f"oisst-{yyyymmdd}.nc"
            ok = False
            for attempt in range(3):
                try:
                    r = session.get(url, timeout=30)
                    if r.status_code == 200:
                        fpath.write_bytes(r.content)
                        ok = True
                        break
                except requests.RequestException:
                    time.sleep(2 * (attempt + 1))
            if not ok:
                print(f"  MISSING day {yyyymmdd} (HTTP failure after retries)")
                continue
            try:
                ds = nc.Dataset(fpath)
                sst = ds.variables["sst"][0, 0, :, :]
                for site_id, (li, lj) in site_idx.items():
                    val = sst[li, lj]
                    rows.append((site_id, d, float(val) if not np.ma.is_masked(val) else np.nan))
                ds.close()
                n_fetched += 1
            except Exception as e:
                print(f"  PARSE FAILURE {yyyymmdd}: {e}")
            finally:
                fpath.unlink(missing_ok=True)

        year_df = pd.DataFrame(rows, columns=["site_id", "date", "sst"])
        year_df.to_csv(year_csv, index=False)

        # per-site-year completeness check
        for site_id in site_idx:
            n_valid = year_df[(year_df.site_id == site_id) & year_df["sst"].notna()].shape[0]
            pct = 100 * n_valid / expected_days
            coverage_rows.append(dict(site_id=site_id, year=year, n_valid=n_valid,
                                       n_expected=expected_days, pct_coverage=round(pct, 2),
                                       below_99pct=bool(pct < 99.0)))

        completed.add(year)
        cp["completed_years"] = sorted(completed)
        save_checkpoint(cp)
        print(f"[done] {year}: {n_fetched}/{expected_days} days fetched "
              f"({time.time()-t0:.1f}s, total elapsed {(time.time()-t_run_start)/60:.1f}min)")

    coverage_df = pd.DataFrame(coverage_rows)
    coverage_df.to_csv(TAB / "taskE2_coverage_report.csv", index=False)
    n_below = coverage_df["below_99pct"].sum()
    print(f"\n=== Coverage report: {n_below}/{len(coverage_df)} site-years below 99% coverage ===")
    if n_below:
        print(coverage_df[coverage_df.below_99pct][["site_id", "year", "pct_coverage"]].to_string(index=False))
    print("\nWrote", TAB / "taskE2_coverage_report.csv")
    print(f"\nTotal wall-clock: {(time.time()-t_run_start)/3600:.2f} hours")


if __name__ == "__main__":
    main()
