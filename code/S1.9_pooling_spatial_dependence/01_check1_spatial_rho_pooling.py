"""
Check 1: recompute the global rho_magnitude interval accounting for
spatial dependence between the 81 sites, three ways, reusing already-
validated machinery from extension/scripts/16_taskE4_distributional_analysis.py
(dersimonian_laird, morans_i) rather than writing new pooling estimators.

(i)   Normal approximation across 81 site point estimates (HANDOFF2's
      original number, reproduced here for direct comparison).
(ii)  Cluster bootstrap: resample the 11 clusters (10 WCMC regions +
      ORIGINAL_9 treated as its own cluster, matching E4's own
      "effectively independent locations" count) WITH REPLACEMENT,
      n_boot=5000, seed fixed; each replicate's statistic is the simple
      mean of rho_magnitude across every site in the resampled clusters
      (clusters resampled whole -- no within-cluster resampling, the
      standard cluster-bootstrap construction for clustered/correlated
      data). 95% CI = 2.5/97.5 percentiles of the bootstrap distribution.
(iii) Region-level random-effects meta-analysis: each of the 11
      clusters' MEAN rho_magnitude is one "study," its variance is the
      standard error of that within-cluster mean (sample variance of
      site-level rho_magnitude within the cluster / n_sites_in_cluster).
      Pooled with the SAME validated dersimonian_laird() function E4
      already used and validated (homogeneous + heterogeneous synthetic
      cases both pass there; not re-validated here since it is the exact
      same function, unmodified).

Also: rho_magnitude's OWN Moran's I (not inferred from a different
variable's residuals, as the spatial-dependence premise for this check
was originally motivated by A1's residual Moran's I) -- using the same
validated morans_i() function.

Cluster unit diagnostic: minimum cross-region distance between any two
accepted sites, checked before trusting "region" as a clean independence
unit (declustering was only enforced WITHIN region at 100 km, not across
region boundaries).

1c: the naive "37% vs ~5% chance" comparison assumes independence across
81 trials. Reported here descriptively instead, with the region-level
breakdown as supporting (not formally chance-corrected) context, per the
brief's own explicit "state that the comparison cannot be made rigorously"
option.

1d: r^2 (variance in peak magnitude explained by the cue), pooled (all
three pooling methods) and per region.

Reads extension/tables/taskE3_site_metrics.csv.
Writes extension/checks/tables/check1_*.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "extension" / "scripts"))
import importlib.util
spec = importlib.util.spec_from_file_location("e4", ROOT / "extension" / "scripts" / "16_taskE4_distributional_analysis.py")
e4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e4)

TAB = ROOT / "extension" / "tables"
OUT = ROOT / "extension" / "checks" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

N_BOOT = 5000
SEED = 20260901
Z95 = 1.959963985


def haversine_km(lat1, lon1, lat2, lon2):
    return e4.haversine_km(lat1, lon1, lat2, lon2)


def main():
    df = pd.read_csv(TAB / "taskE3_site_metrics.csv")
    df = df.dropna(subset=["rho_magnitude"]).reset_index(drop=True)
    print(f"n sites with valid rho_magnitude: {len(df)}")

    # ---- Record length uniformity check (feeds Check 2 too, reported here since
    # it directly bears on Check 1's "n=81 independent obs" framing as well) ----
    print("\n=== Record length check ===")
    print(df["n_years"].describe().to_string())

    # ---- Cross-region minimum distance diagnostic ----
    print("\n=== Cross-region minimum distance diagnostic ===")
    min_cross_dist = np.inf
    min_pair = None
    regions = df["region"].unique()
    for i, r1 in enumerate(regions):
        for r2 in regions[i + 1:]:
            g1 = df[df.region == r1]
            g2 = df[df.region == r2]
            for _, s1 in g1.iterrows():
                for _, s2 in g2.iterrows():
                    d = haversine_km(s1.pixel_lat, s1.pixel_lon, s2.pixel_lat, s2.pixel_lon)
                    if d < min_cross_dist:
                        min_cross_dist = d
                        min_pair = (s1.site_id, s2.site_id)
    print(f"Minimum cross-region distance: {min_cross_dist:.1f} km, between {min_pair}")
    print(f"(within-region declustering floor was 100 km)")

    # ---- rho_magnitude's own Moran's I ----
    coords = df[["pixel_lat", "pixel_lon"]].to_numpy()
    I_rho, p_rho = e4.morans_i(coords, df["rho_magnitude"].to_numpy())
    print(f"\nrho_magnitude Moran's I = {I_rho:.4f}, p = {p_rho:.4f}")

    # ---- (i) Normal approximation across 81 sites ----
    mean_naive = df["rho_magnitude"].mean()
    se_naive = df["rho_magnitude"].std(ddof=1) / np.sqrt(len(df))
    ci_naive = (mean_naive - Z95 * se_naive, mean_naive + Z95 * se_naive)
    print(f"\n(i) naive normal approx (n=81): mean={mean_naive:.4f} CI=[{ci_naive[0]:.4f},{ci_naive[1]:.4f}]")

    # ---- (ii) Cluster bootstrap ----
    clusters = sorted(df["region"].unique())
    cluster_sites = {c: df[df.region == c]["rho_magnitude"].to_numpy() for c in clusters}
    n_clusters = len(clusters)
    rng = np.random.default_rng(SEED)
    boot_means = np.empty(N_BOOT)
    for b in range(N_BOOT):
        sampled_clusters = rng.choice(clusters, size=n_clusters, replace=True)
        vals = np.concatenate([cluster_sites[c] for c in sampled_clusters])
        boot_means[b] = vals.mean()
    mean_boot = boot_means.mean()
    ci_boot = np.percentile(boot_means, [2.5, 97.5])
    print(f"(ii) cluster bootstrap (11 clusters, n_boot={N_BOOT}): "
          f"mean={mean_boot:.4f} CI=[{ci_boot[0]:.4f},{ci_boot[1]:.4f}]")

    # ---- (iii) Region-level random-effects (reusing E4's validated dersimonian_laird) ----
    region_effect, region_var, region_n = [], [], []
    for c in clusters:
        vals = cluster_sites[c]
        region_effect.append(vals.mean())
        region_var.append(vals.var(ddof=1) / len(vals) if len(vals) > 1 else np.nan)
        region_n.append(len(vals))
    region_effect, region_var = np.array(region_effect), np.array(region_var)
    valid = np.isfinite(region_var) & (region_var > 0)
    re_result = e4.dersimonian_laird(region_effect[valid], region_var[valid])
    print(f"(iii) region-level random-effects (DerSimonian-Laird, {valid.sum()}/{n_clusters} regions "
          f"with n>=2 for a variance estimate): pooled={re_result['pooled']:.4f} "
          f"CI=[{re_result['ci'][0]:.4f},{re_result['ci'][1]:.4f}] tau2={re_result['tau2']:.5f} I2={re_result['I2']:.1f}%")

    pooled_summary = pd.DataFrame([
        dict(method="i_normal_approx_n81", pooled=mean_naive, ci_lo=ci_naive[0], ci_hi=ci_naive[1],
             r_squared=mean_naive ** 2, excludes_zero=not (ci_naive[0] <= 0 <= ci_naive[1])),
        dict(method="ii_cluster_bootstrap_11clusters", pooled=mean_boot, ci_lo=ci_boot[0], ci_hi=ci_boot[1],
             r_squared=mean_boot ** 2, excludes_zero=not (ci_boot[0] <= 0 <= ci_boot[1])),
        dict(method="iii_region_random_effects_DL", pooled=re_result["pooled"], ci_lo=re_result["ci"][0],
             ci_hi=re_result["ci"][1], r_squared=re_result["pooled"] ** 2,
             excludes_zero=not (re_result["ci"][0] <= 0 <= re_result["ci"][1])),
    ])
    pooled_summary.to_csv(OUT / "check1_pooled_comparison.csv", index=False)
    print("\n" + pooled_summary.to_string(index=False))

    # ---- 1b: per-region table ----
    region_rows = []
    for i, c in enumerate(clusters):
        vals = cluster_sites[c]
        m = vals.mean()
        se = vals.std(ddof=1) / np.sqrt(len(vals)) if len(vals) > 1 else np.nan
        ci = (m - Z95 * se, m + Z95 * se) if np.isfinite(se) else (np.nan, np.nan)
        n_sig = int(((df[df.region == c]["rho_magnitude_ci_lo"] > 0) |
                      (df[df.region == c]["rho_magnitude_ci_hi"] < 0)).sum())
        region_rows.append(dict(region=c, n_sites=len(vals), mean_rho=m, ci_lo=ci[0], ci_hi=ci[1],
                                 r_squared=m ** 2, n_individually_significant=n_sig))
    region_df = pd.DataFrame(region_rows).sort_values("mean_rho", ascending=False)
    region_df.to_csv(OUT / "check1_per_region.csv", index=False)
    print("\n=== 1b: per-region mean rho_magnitude ===")
    print(region_df.to_string(index=False))

    # ---- 1c: descriptive significance breakdown (not chance-corrected across 81) ----
    n_sig_total = int(((df["rho_magnitude_ci_lo"] > 0) | (df["rho_magnitude_ci_hi"] < 0)).sum())
    n_regions_with_any_sig = int((region_df["n_individually_significant"] > 0).sum())
    print(f"\n=== 1c: descriptive significance summary ===")
    print(f"{n_sig_total}/{len(df)} sites individually significant ({100*n_sig_total/len(df):.1f}%)")
    print(f"{n_regions_with_any_sig}/{n_clusters} regions have >=1 individually significant site")
    print(f"rho_magnitude Moran's I = {I_rho:.4f} (p={p_rho:.4f}) -- "
          f"{'significant spatial autocorrelation detected' if p_rho < 0.05 else 'no significant spatial autocorrelation detected'}")

    with open(OUT / "check1_diagnostics.txt", "w") as f:
        f.write(f"min_cross_region_distance_km: {min_cross_dist:.2f}\n")
        f.write(f"min_cross_region_pair: {min_pair}\n")
        f.write(f"rho_magnitude_morans_I: {I_rho:.4f}\n")
        f.write(f"rho_magnitude_morans_p: {p_rho:.4f}\n")
        f.write(f"n_sig_total: {n_sig_total}/{len(df)}\n")
        f.write(f"n_regions_with_any_sig: {n_regions_with_any_sig}/{n_clusters}\n")
    print("\nWrote", OUT / "check1_pooled_comparison.csv")
    print("Wrote", OUT / "check1_per_region.csv")
    print("Wrote", OUT / "check1_diagnostics.txt")


if __name__ == "__main__":
    main()
