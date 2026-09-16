"""
Task E1: general nearest-valid-ocean-pixel utility (spiral outward search
over the OISST 0.25-degree grid, using the live land-sea mask, same source
and convention audit Task 7a used: lsmask.oisst.nc via PSL THREDDS,
1.0=ocean, 0.0=land).

VALIDATION (required before trusting this on 60-80 new sites): run it on
the original 9 sites' NOMINAL coordinates (lib.sites.py's "requested"
values, not the already-corrected "oisst" values) and confirm it
reproduces exactly the pixels audit Task 7a independently verified,
including Aqaba's ~14 km correction to the nearest verified open-water
cell. This is a free regression test against a known answer -- if it does
not reproduce Task 7a's numbers exactly, the utility is not trusted for
new sites.

Writes extension/tables/taskE1_nearest_pixel_validation.csv.
"""
import sys
import time
from math import radians, sin, cos, asin, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.sites import SITES  # noqa: E402

OUT = ROOT / "extension" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://psl.noaa.gov/thredds/dodsC/Datasets/noaa.oisst.v2.highres/lsmask.oisst.nc.ascii"

_mask_cache = {}


def latlon_to_idx(lat, lon):
    lat_idx = round((lat + 89.875) / 0.25)
    lon_idx = round((lon - 0.125) / 0.25) % 1440
    return lat_idx, lon_idx


def idx_to_latlon(lat_idx, lon_idx):
    return lat_idx * 0.25 - 89.875, (lon_idx % 1440) * 0.25 + 0.125


def haversine_km(lat1, lon1, lat2, lon2):
    lon1_180 = ((lon1 + 180) % 360) - 180
    lon2_180 = ((lon2 + 180) % 360) - 180
    lat1r, lon1r, lat2r, lon2r = map(radians, [lat1, lon1_180, lat2, lon2_180])
    dlat, dlon = lat2r - lat1r, lon2r - lon1r
    a = sin(dlat / 2) ** 2 + cos(lat1r) * cos(lat2r) * sin(dlon / 2) ** 2
    return 2 * 6371.0 * asin(sqrt(a))


def fetch_mask_point(lat_idx, lon_idx, max_retries=4):
    key = (lat_idx, lon_idx)
    if key in _mask_cache:
        return _mask_cache[key]
    url = f"{BASE}?lsmask%5B0:1:0%5D%5B{lat_idx}:1:{lat_idx}%5D%5B{lon_idx}:1:{lon_idx}%5D"
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200 and "lsmask.lsmask" in r.text:
                for line in r.text.splitlines():
                    if line.startswith("[0][0], "):
                        val = float(line.split(",")[1].strip())
                        _mask_cache[key] = val
                        return val
        except requests.RequestException:
            pass
        time.sleep(2 * attempt)
    raise RuntimeError(f"failed to fetch mask at idx ({lat_idx},{lon_idx})")


def nearest_valid_ocean_pixel(nominal_lat, nominal_lon_0360, max_radius_pixels=12):
    """Spiral outward from the nominal coordinate's nearest grid index,
    ring by ring, returning the first OCEAN pixel found, preferring
    smaller radius, and among equal-radius candidates the one closest in
    true (haversine) distance to the nominal point."""
    lat0_idx, lon0_idx = latlon_to_idx(nominal_lat, nominal_lon_0360)
    for radius in range(0, max_radius_pixels + 1):
        candidates = []
        for dlat in range(-radius, radius + 1):
            for dlon in range(-radius, radius + 1):
                if max(abs(dlat), abs(dlon)) != radius:
                    continue  # only the ring at this exact radius (Chebyshev distance)
                li, lj = lat0_idx + dlat, lon0_idx + dlon
                if li < 0 or li >= 720:
                    continue
                candidates.append((li, lj))
        # sort candidates by true haversine distance to nominal point
        scored = []
        for (li, lj) in candidates:
            lat_c, lon_c = idx_to_latlon(li, lj)
            d = haversine_km(nominal_lat, nominal_lon_0360, lat_c, lon_c)
            scored.append((d, li, lj, lat_c, lon_c))
        scored.sort(key=lambda x: x[0])
        for (d, li, lj, lat_c, lon_c) in scored:
            val = fetch_mask_point(li, lj)
            if val == 1.0:
                return dict(lat=lat_c, lon=lon_c, distance_km=d, radius_pixels=radius)
    return None


def main():
    print("=== E1 validation: reproduce audit Task 7a's pixels exactly for the original 9 sites ===")
    rows = []
    for name, cfg in SITES.items():
        req_lat, req_lon = cfg["requested"]
        req_lon_0360 = req_lon % 360
        t0 = time.time()
        result = nearest_valid_ocean_pixel(req_lat, req_lon_0360)
        expected_lat, expected_lon = cfg["oisst"]
        match = np.isclose(result["lat"], expected_lat, atol=1e-6) and np.isclose(result["lon"], expected_lon, atol=1e-6)
        print(f"{name}: nominal=({req_lat},{req_lon})  utility_found=({result['lat']:.3f},{result['lon']:.3f}) "
              f"dist={result['distance_km']:.2f}km  expected(audit Task 7a)=({expected_lat},{expected_lon})  "
              f"MATCH={match}  ({time.time()-t0:.1f}s)")
        rows.append(dict(site=name, requested_lat=req_lat, requested_lon=req_lon,
                          utility_lat=result["lat"], utility_lon=result["lon"],
                          utility_distance_km=round(result["distance_km"], 3),
                          audit_task7a_lat=expected_lat, audit_task7a_lon=expected_lon,
                          exact_match=bool(match)))

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "taskE1_nearest_pixel_validation.csv", index=False)
    all_match = out["exact_match"].all()
    print(f"\nAll 9 sites match audit Task 7a exactly: {all_match}")
    print("Wrote", OUT / "taskE1_nearest_pixel_validation.csv")
    if not all_match:
        print("VALIDATION FAILED -- per audit rules, do not trust this utility on new sites until this is resolved.")
    return all_match


if __name__ == "__main__":
    main()
