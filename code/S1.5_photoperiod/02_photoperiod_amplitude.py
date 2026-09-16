"""
Photoperiod, Section 2 (the core, non-reparameterized question): how much
information does the photoperiod channel carry at each site, and does it
degrade where the thermal cue does (below the validated 1.13 degC A1
breakpoint from AXES81 Section 2d)?

Per site (deterministic given latitude, no interannual variation --
lib.photoperiod.daylength_hours, validated in Section 1, reused
unmodified): annual daylength range (max-min, hours and minutes) and the
maximum day-to-day rate of change of daylength (minutes/day).

Breakpoint model (2d) reuses AXES81's own validated grid-search
piecewise-linear estimator (extension/axes81/scripts/04_axes81_breakpoint.py,
already validated there against synthetic known-breakpoint data -- not
re-validated here since the code is imported unmodified, not rewritten).

Reads extension/axes81/tables/axes81_2d_phase_sd_distribution.csv,
extension/axes81/tables/axes81_2d_breakpoint.csv.
Writes extension/axes81/photoperiod/tables/photoperiod_02_*.csv,
extension/axes81/photoperiod/figures/photoperiod_amplitude_vs_A1.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "extension" / "axes81" / "scripts"))
from lib.photoperiod import daylength_hours  # noqa: E402
import importlib.util
spec_bp = importlib.util.spec_from_file_location("bp", ROOT / "extension" / "axes81" / "scripts" / "04_axes81_breakpoint.py")
bp_mod = importlib.util.module_from_spec(spec_bp)
spec_bp.loader.exec_module(bp_mod)

AX = ROOT / "extension" / "axes81" / "tables"
OUT = ROOT / "extension" / "axes81" / "photoperiod" / "tables"
FIG = ROOT / "extension" / "axes81" / "photoperiod" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999", "#332288", "#AA4499"]
DOY = np.arange(1, 366)
THERMAL_BP = 1.1255416872941741


def fisher_ci(r, n, alpha=0.05):
    z = np.arctanh(np.clip(r, -0.9999, 0.9999))
    se = 1 / np.sqrt(n - 3)
    zcrit = 1.959963985
    return np.tanh(z - zcrit * se), np.tanh(z + zcrit * se)


def summarize(g, col):
    v = g[col]
    return pd.Series(dict(n=len(v), median=v.median(), iqr_lo=v.quantile(0.25), iqr_hi=v.quantile(0.75),
                           min=v.min(), max=v.max()))


def main():
    sites = pd.read_csv(AX / "axes81_2d_phase_sd_distribution.csv")

    rows = []
    for row in sites.itertuples():
        lat = row.pixel_lat
        dl = daylength_hours(DOY, lat)
        rng_h = dl.max() - dl.min()
        rng_min = rng_h * 60
        diffs_min_per_day = np.diff(dl) * 60  # includes wraparound gap at year boundary ignored (365->1 not needed)
        max_rate = np.abs(diffs_min_per_day).max()
        doy_max_rate = DOY[1:][np.argmax(np.abs(diffs_min_per_day))]
        rows.append(dict(site_id=row.site_id, region=row.region, pixel_lat=lat, abs_lat=row.abs_lat,
                          mean_A1=row.mean_A1, daylength_range_hours=rng_h, daylength_range_minutes=rng_min,
                          max_rate_min_per_day=max_rate, doy_of_max_rate=doy_max_rate))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "photoperiod_02_per_site_amplitude.csv", index=False)
    n = len(df)
    print(f"n sites = {n}")

    # ---- 2a: global + regional distribution ----
    print("\n=== 2a: annual daylength range (hours), 81 sites ===")
    print(summarize(df, "daylength_range_hours").round(3).to_string())
    print("\n=== 2a: max rate of change (minutes/day), 81 sites ===")
    print(summarize(df, "max_rate_min_per_day").round(3).to_string())
    print(f"typical DOY of max rate: median={df.doy_of_max_rate.median():.0f} "
          f"(equinoxes ~doy 79-80 and ~265-266)")

    print("\n=== 2a: by region ===")
    by_region_range = df.groupby("region").apply(lambda g: summarize(g, "daylength_range_hours"), include_groups=False).sort_values("median")
    by_region_rate = df.groupby("region").apply(lambda g: summarize(g, "max_rate_min_per_day"), include_groups=False).sort_values("median")
    by_region_range.to_csv(OUT / "photoperiod_02a_by_region_range.csv")
    by_region_rate.to_csv(OUT / "photoperiod_02a_by_region_rate.csv")
    print("-- daylength range (h) --")
    print(by_region_range.round(3).to_string())
    print("-- max rate (min/day) --")
    print(by_region_rate.round(3).to_string())

    # ---- 2b: relationship with latitude (described, not fitted) and A1 (fitted) ----
    print("\n=== 2b: photoperiod amplitude vs |latitude| (deterministic; representative values) ===")
    for lat_val in [0, 5, 10, 15, 20, 25, 30]:
        dl = daylength_hours(DOY, lat_val)
        print(f"  |lat|={lat_val:2d}: daylength range = {(dl.max()-dl.min()):.3f} h "
              f"({(dl.max()-dl.min())*60:.1f} min)")

    r_a1, ci_a1 = df["daylength_range_hours"].corr(df["mean_A1"]), None
    lo, hi = fisher_ci(r_a1, n)
    print(f"\n=== 2b: r(daylength_range_hours, mean_A1) = {r_a1:.4f}  95% CI=[{lo:.4f},{hi:.4f}] ===")
    pd.DataFrame([dict(pair="daylength_range_hours vs mean_A1", r=r_a1, ci_lo=lo, ci_hi=hi, n=n)]).to_csv(
        OUT / "photoperiod_02b_correlation_with_A1.csv", index=False)

    # ---- 2c: by amplitude class (breakpoint + quartile) ----
    print(f"\n=== 2c: photoperiod amplitude by thermal amplitude class (breakpoint={THERMAL_BP:.3f} degC) ===")
    df["amp_class_breakpoint"] = np.where(df["mean_A1"] < THERMAL_BP, f"below breakpoint (A1<{THERMAL_BP:.2f})",
                                           f"above breakpoint (A1>={THERMAL_BP:.2f})")
    for col in ["daylength_range_hours", "max_rate_min_per_day"]:
        t = df.groupby("amp_class_breakpoint").apply(lambda g: summarize(g, col), include_groups=False)
        t.to_csv(OUT / f"photoperiod_02c_by_breakpoint_{col}.csv")
        print(f"-- {col} --")
        print(t.round(3).to_string())

    edges = [df["mean_A1"].min() - 1e-9, 0.99, 1.72, 2.66, df["mean_A1"].max() + 1e-9]
    labels = ["Q1 (A1<0.99)", "Q2 (0.99-1.72)", "Q3 (1.72-2.66)", "Q4 (A1>=2.66)"]
    df["amp_class_quartile"] = pd.cut(df["mean_A1"], bins=edges, labels=labels)
    print(f"\n=== 2c: photoperiod amplitude by A1 quartile ===")
    for col in ["daylength_range_hours", "max_rate_min_per_day"]:
        t = df.groupby("amp_class_quartile", observed=True).apply(lambda g: summarize(g, col), include_groups=False)
        t.to_csv(OUT / f"photoperiod_02c_by_quartile_{col}.csv")
        print(f"-- {col} --")
        print(t.round(3).to_string())

    # ---- 2d: breakpoint model on photoperiod amplitude ~ A1 (reused, unmodified) ----
    print("\n=== 2d: breakpoint, daylength_range_hours ~ A1 (reusing AXES81's validated grid-search estimator) ===")
    x, y = df["mean_A1"].to_numpy(), df["daylength_range_hours"].to_numpy()
    bp_val, coef, ssr = bp_mod.grid_search_breakpoint(x, y)
    lo_bp, hi_bp, _ = bp_mod.bootstrap_breakpoint_ci(x, y)
    print(f"  breakpoint A1 = {bp_val:.3f}  95% CI=[{lo_bp:.3f},{hi_bp:.3f}]")
    print(f"  slope before = {coef[1]:.3f} h/degC, slope after = {coef[1]+coef[2]:.3f} h/degC")
    print(f"  compare to thermal (phase circular SD) breakpoint: {THERMAL_BP:.3f} [0.974,1.233]")
    pd.DataFrame([dict(predictor="A1", breakpoint=bp_val, ci_lo=lo_bp, ci_hi=hi_bp,
                        slope_before=coef[1], slope_after=coef[1] + coef[2],
                        thermal_breakpoint_for_comparison=THERMAL_BP)]).to_csv(
        OUT / "photoperiod_02d_breakpoint.csv", index=False)

    # ---- figure ----
    fig, ax = plt.subplots(figsize=(8, 6))
    for i, (region, g) in enumerate(df.groupby("region")):
        ax.scatter(g["mean_A1"], g["daylength_range_hours"], color=OKABE_ITO[i % len(OKABE_ITO)], s=40, label=region)
    ax.axvline(THERMAL_BP, color="black", ls="--", lw=1.2, label=f"thermal breakpoint (A1={THERMAL_BP:.2f})")
    ax.axvspan(0.974, 1.233, color="grey", alpha=0.15)
    ax.set_xlabel("mean A1 (degC)")
    ax.set_ylabel("annual daylength range (hours)")
    ax.set_title(f"Photoperiod amplitude vs seasonal thermal amplitude, 81 sites\n"
                 f"(r={r_a1:.3f}; dashed line = thermal breakpoint from phase circular SD)")
    ax.legend(fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "photoperiod_amplitude_vs_A1.png", dpi=150)
    print("\nWrote", FIG / "photoperiod_amplitude_vs_A1.png")
    print("Wrote all Section 2 tables to", OUT)


if __name__ == "__main__":
    main()
