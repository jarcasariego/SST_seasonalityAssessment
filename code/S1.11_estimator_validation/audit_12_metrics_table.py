"""
Assembles the single tidy deliverable ./data/processed/metrics.csv:
columns site, year (or window_start-window_end for windowed metrics),
metric, value, ci_lo, ci_hi, plus a few disambiguating extra columns
(product, extraction, bin_width, offset_days, width_days) that are populated
only where relevant to that metric and left blank otherwise. This does not
recompute anything -- it is a long-format reshape of the per-stage CSVs
already written by scripts 03-09, so every value here traces directly back
to the script and row that produced it (see output/results.md for the
specific cross-references used in the prose).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "audit" / "processed_corrected"


def main():
    rows = []

    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    for _, r in fits.iterrows():
        if r["excluded_low_coverage"]:
            continue
        for metric, val in [("M", r["M"]), ("A1", r["A1"]), ("phase_doy", r["phase_doy"]), ("R2_harmonic_fit", r["R2"])]:
            rows.append(dict(site=r["site"], year=r["year"], window=np.nan, metric=metric, value=val,
                              ci_lo=np.nan, ci_hi=np.nan, product=r["product"], extraction=r["extraction"],
                              bin_width=np.nan, offset_days=np.nan, width_days=np.nan))

    colwell = pd.read_csv(PROC / "colwell.csv")
    for _, r in colwell.iterrows():
        rows.append(dict(site=r["site"], year=np.nan, window=f"{int(r['window_start'])}-{int(r['window_end'])}",
                          metric=f"colwell_P_{r['series']}", value=r["P"], ci_lo=np.nan, ci_hi=np.nan,
                          product="OISST_v2.1", extraction="single_pixel", bin_width=r["bin_width"],
                          offset_days=np.nan, width_days=np.nan))
        rows.append(dict(site=r["site"], year=np.nan, window=f"{int(r['window_start'])}-{int(r['window_end'])}",
                          metric=f"colwell_C_{r['series']}", value=r["C"], ci_lo=np.nan, ci_hi=np.nan,
                          product="OISST_v2.1", extraction="single_pixel", bin_width=r["bin_width"],
                          offset_days=np.nan, width_days=np.nan))
        rows.append(dict(site=r["site"], year=np.nan, window=f"{int(r['window_start'])}-{int(r['window_end'])}",
                          metric=f"colwell_M_{r['series']}", value=r["M"], ci_lo=np.nan, ci_hi=np.nan,
                          product="OISST_v2.1", extraction="single_pixel", bin_width=r["bin_width"],
                          offset_days=np.nan, width_days=np.nan))

    spectral = pd.read_csv(PROC / "spectral.csv")
    for _, r in spectral.iterrows():
        w = f"{int(r['window_start'])}-{int(r['window_end'])}"
        rows.append(dict(site=r["site"], year=np.nan, window=w, metric="lag1_ac", value=r["lag1_ac"],
                          ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1", extraction="single_pixel",
                          bin_width=np.nan, offset_days=np.nan, width_days=np.nan))
        rows.append(dict(site=r["site"], year=np.nan, window=w, metric="efolding_days", value=r["efolding_days"],
                          ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1", extraction="single_pixel",
                          bin_width=np.nan, offset_days=np.nan, width_days=np.nan))
        beta_val = r["beta"] if r["beta_reliable"] else np.nan
        rows.append(dict(site=r["site"], year=np.nan, window=w, metric="spectral_beta", value=beta_val,
                          ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1", extraction="single_pixel",
                          bin_width=np.nan, offset_days=np.nan, width_days=np.nan))

    cue = pd.read_csv(PROC / "cue_reliability.csv")
    if "rho_magnitude" in cue.columns:
        cue_default = cue[cue.get("is_default", True) == True]
        for _, r in cue_default.dropna(subset=["rho_magnitude"]).iterrows():
            w = f"{int(r['window_start'])}-{int(r['window_end'])}"
            rows.append(dict(site=r["site"], year=np.nan, window=w, metric="rho_magnitude", value=r["rho_magnitude"],
                              ci_lo=r["rho_magnitude_ci_lo"], ci_hi=r["rho_magnitude_ci_hi"],
                              product="OISST_v2.1", extraction="single_pixel", bin_width=np.nan,
                              offset_days=r["offset_days"], width_days=r["width_days"]))
            rows.append(dict(site=r["site"], year=np.nan, window=w, metric="rho_timing", value=r["rho_timing"],
                              ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1", extraction="single_pixel",
                              bin_width=np.nan, offset_days=r["offset_days"], width_days=r["width_days"]))

    phase = pd.read_csv(PROC / "phase_circular.csv")
    for _, r in phase.iterrows():
        rows.append(dict(site=r["site"], year=np.nan, window="all_years", metric="circular_mean_phase_doy",
                          value=r["circular_mean_phase_doy"], ci_lo=np.nan, ci_hi=np.nan,
                          product="OISST_v2.1", extraction="single_pixel", bin_width=np.nan,
                          offset_days=np.nan, width_days=np.nan))
        rows.append(dict(site=r["site"], year=np.nan, window="all_years", metric="mean_resultant_length_R",
                          value=r["mean_resultant_length_R"], ci_lo=np.nan, ci_hi=np.nan,
                          product="OISST_v2.1", extraction="single_pixel", bin_width=np.nan,
                          offset_days=np.nan, width_days=np.nan))
        rows.append(dict(site=r["site"], year=np.nan, window="last15_minus_first15",
                          metric="phase_shift_days", value=r["phase_shift_last_minus_first_days"],
                          ci_lo=r["phase_shift_ci_lo"], ci_hi=r["phase_shift_ci_hi"],
                          product="OISST_v2.1", extraction="single_pixel", bin_width=np.nan,
                          offset_days=np.nan, width_days=np.nan))

    trends = pd.read_csv(PROC / "trends.csv")
    for _, r in trends.iterrows():
        rows.append(dict(site=r["site"], year=np.nan, window="full_record", metric=f"trend_slope_{r['metric']}",
                          value=r["slope"], ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1",
                          extraction="single_pixel", bin_width=np.nan, offset_days=np.nan, width_days=np.nan))

    # Cross-site summary statistics quoted directly in output/results.md and
    # figures/caption.md. Added as their own rows (rather than leaving the
    # prose to cite a nearby-but-not-identical per-site-year value) so every
    # number in the prose has an EXACT match in this table, per the task's
    # "every number referenced to a line in metrics.csv" requirement.
    o = fits[(fits["product"] == "OISST_v2.1") & (fits["extraction"] == "single_pixel") & (~fits["excluded_low_coverage"])]
    site_mean_A1 = o.groupby("site")["A1"].mean()
    summary_rows = [
        dict(metric="summary_A1_range_across_sites", value=site_mean_A1.max() - site_mean_A1.min(),
             site=f"{site_mean_A1.idxmax()}_minus_{site_mean_A1.idxmin()}"),
        dict(metric="summary_A1_site_mean_max", value=site_mean_A1.max(), site=site_mean_A1.idxmax()),
        dict(metric="summary_A1_site_mean_min", value=site_mean_A1.min(), site=site_mean_A1.idxmin()),
        dict(metric="summary_mean_R_across_sites", value=phase["mean_resultant_length_R"].mean(), site="all_sites"),
        dict(metric="summary_colwell_P_bin_spread_mean",
             value=(colwell[colwell["series"] == "detrended"].groupby(["site", "bin_width"])["P"].mean()
                    .unstack().apply(lambda r: r.max() - r.min(), axis=1).mean()),
             site="all_sites"),
    ]
    for sr in summary_rows:
        rows.append(dict(site=sr["site"], year=np.nan, window="cross_site_summary", metric=sr["metric"],
                          value=sr["value"], ci_lo=np.nan, ci_hi=np.nan, product="OISST_v2.1",
                          extraction="single_pixel", bin_width=np.nan, offset_days=np.nan, width_days=np.nan))

    out = pd.DataFrame(rows)
    out.to_csv(PROC / "metrics.csv", index=False)
    print("Wrote", PROC / "metrics.csv", "rows:", len(out))


if __name__ == "__main__":
    main()
