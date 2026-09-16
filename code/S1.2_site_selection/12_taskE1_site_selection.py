"""
Task E1: stratified global site selection from the UNEP-WCMC Global
Distribution of Coral Reefs v4.1 polygon layer (17,504 features, fetched
via the confirmed ArcGIS REST FeatureServer with server-side geometry
simplification -- maxAllowableOffset=0.01 deg, geometryPrecision=3 --
purely to keep transfer size tractable; a simple vertex-mean of each
simplified polygon's exterior ring is used as that reef feature's
representative point, adequate for site SAMPLING, not for any area or
shape analysis). NOTE ON LAYER CHOICE: the FeatureServer's point layer
(layer 0, 925 features) was checked first and found to be a real but
REGIONALLY-LIMITED dataset (100% within the Eastern Pacific/Gulf of
California, lat 14.7-32.4N, lon -118 to -84) -- not a global sample --
so the polygon layer (layer 1) is used instead, as it is the actually
comprehensive, genuinely global product.

10 regions (bounding boxes, reported below with counts), each sampled with
a minimum-distance de-clustering rule (100 km) applied greedily to a
randomly-shuffled candidate order, so nearby points on the same reef
system don't dominate a region's sample. Each accepted candidate is then
validated against the live OISST land-sea mask via the utility from
11_taskE1_nearest_ocean_pixel.py (already validated against the audit's
original 9 sites, exact match); a candidate is REJECTED (not silently
substituted) if the nearest valid open-water pixel is more than 50 km
away, which would indicate the WCMC point sits somewhere the 0.25-degree
OISST grid cannot usefully resolve (e.g. deep inside a narrow lagoon).

Target: ~7-8 accepted sites per region where the raw candidate pool
supports it; Eastern_Atlantic_West_Africa (13 raw candidates) and
Eastern_Pacific (8 raw candidates) are tried exhaustively and will yield
fewer -- reported honestly, not padded.

The original 9 sites are added back explicitly as an identifiable,
already-verified subset (not re-selected from WCMC).

Writes extension/tables/taskE1_site_selection.csv (final site list with
region, nominal WCMC coordinate, resolved OISST pixel, distance,
land-mask check) and extension/data/wcmc_reef_polygon_centroids_regions.csv
(the full candidate pool with region labels, for reference/reproducibility).
"""
import sys
import time
from math import radians, sin, cos, asin, sqrt
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib.sites import SITES  # noqa: E402
import importlib.util
spec = importlib.util.spec_from_file_location("nvop", Path(__file__).resolve().parent / "11_taskE1_nearest_ocean_pixel.py")
nvop = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nvop)

DATA = ROOT / "extension" / "data"
TAB = ROOT / "extension" / "tables"
MIN_DIST_KM = 100.0
MAX_REJECT_DIST_KM = 50.0
TARGET_PER_REGION = 8
SEED = 20260901


def region_of(lat, lon):
    if -100 <= lon <= -30 and -20 <= lat <= 32:
        return "Western_Atlantic_Caribbean_Brazil"
    if -30 <= lon <= 15 and -35 <= lat <= 20:
        return "Eastern_Atlantic_West_Africa"
    if 32 <= lon <= 62 and 10 <= lat <= 30:
        return "Red_Sea_Persian_Gulf"
    if 20 <= lon <= 65 and -30 <= lat <= 10:
        return "Western_Indian_Ocean"
    if 65 <= lon <= 100 and -30 <= lat <= 25:
        return "Central_Indian_Ocean"
    if 95 <= lon <= 140 and -12 <= lat <= 29:
        return "Coral_Triangle_SE_Asia"
    if 110 <= lon <= 155 and -35 <= lat <= -10:
        return "Australia"
    if 140 <= lon <= 180 and -25 <= lat <= 20:
        return "Western_Central_Pacific"
    if -180 <= lon <= -120 and -30 <= lat <= 25:
        return "South_Central_Pacific_Polynesia"
    if -120 <= lon <= -75 and -20 <= lat <= 30:
        return "Eastern_Pacific"
    return "UNASSIGNED"


def haversine_km(lat1, lon1, lat2, lon2):
    lon1_180 = ((lon1 + 180) % 360) - 180
    lon2_180 = ((lon2 + 180) % 360) - 180
    lat1r, lon1r, lat2r, lon2r = map(radians, [lat1, lon1_180, lat2, lon2_180])
    dlat, dlon = lat2r - lat1r, lon2r - lon1r
    a = sin(dlat / 2) ** 2 + cos(lat1r) * cos(lat2r) * sin(dlon / 2) ** 2
    return 2 * 6371.0 * asin(sqrt(a))


def declustered_order(candidates, min_dist_km, seed):
    """Greedy min-distance de-clustering over a randomly shuffled order."""
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(candidates))
    accepted = []
    for i in idx:
        lat, lon = candidates[i]
        if all(haversine_km(lat, lon, a[0], a[1]) >= min_dist_km for a in accepted):
            accepted.append((lat, lon, i))
    return accepted


def main():
    df = pd.read_csv(DATA / "wcmc_reef_polygon_centroids.csv")
    df["region"] = df.apply(lambda r: region_of(r["lat"], r["lon"]), axis=1)
    df.to_csv(DATA / "wcmc_reef_polygon_centroids_regions.csv", index=False)

    region_counts_raw = df["region"].value_counts()
    print("=== Raw candidate counts per region ===")
    print(region_counts_raw.to_string())

    rows = []
    for region, g in df[df.region != "UNASSIGNED"].groupby("region"):
        candidates = list(zip(g["lat"].to_numpy(), g["lon"].to_numpy()))
        ordered = declustered_order(candidates, MIN_DIST_KM, SEED + hash(region) % 1000)
        print(f"\n=== {region}: {len(candidates)} raw candidates, "
              f"{len(ordered)} after {MIN_DIST_KM}km de-clustering ===")

        n_accepted, n_rejected = 0, 0
        for (lat, lon, _) in ordered:
            if n_accepted >= TARGET_PER_REGION:
                break
            lon_0360 = lon % 360
            result = nvop.nearest_valid_ocean_pixel(lat, lon_0360)
            if result is None or result["distance_km"] > MAX_REJECT_DIST_KM:
                n_rejected += 1
                continue
            n_accepted += 1
            rows.append(dict(site_id=f"{region}_{n_accepted:02d}", region=region,
                              wcmc_lat=lat, wcmc_lon=lon,
                              pixel_lat=result["lat"], pixel_lon=result["lon"],
                              pixel_distance_km=round(result["distance_km"], 2),
                              source="WCMC_v4.1"))
        print(f"  accepted {n_accepted}, rejected {n_rejected} (land-mask distance > {MAX_REJECT_DIST_KM}km)")

    # Add back the original 9 sites as an identifiable subset
    for name, cfg in SITES.items():
        lat_c, lon_c = cfg["oisst"]
        req_lat, req_lon = cfg["requested"]
        rows.append(dict(site_id=f"ORIGINAL_9_{name}", region="ORIGINAL_9",
                          wcmc_lat=req_lat, wcmc_lon=req_lon % 360,
                          pixel_lat=lat_c, pixel_lon=lon_c,
                          pixel_distance_km=round(haversine_km(req_lat, req_lon % 360, lat_c, lon_c), 2),
                          source="original_audit_9"))

    out = pd.DataFrame(rows)
    out.to_csv(TAB / "taskE1_site_selection.csv", index=False)
    print(f"\n=== TOTAL sites selected (excl. original 9): {len(out[out.region != 'ORIGINAL_9'])} ===")
    print(out[out.region != "ORIGINAL_9"].groupby("region").size().to_string())
    print(f"\nGrand total (incl. original 9): {len(out)}")
    print("\nWrote", TAB / "taskE1_site_selection.csv")


if __name__ == "__main__":
    main()
