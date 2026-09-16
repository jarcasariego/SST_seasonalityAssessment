"""
Axes81, Section 2d: distribution of phase circular SD (days) across all 81
sites, and whether it saturates above A1 ~ 2 degC -- a formal breakpoint
estimate, not eyeballed, validated against a synthetic known-breakpoint
case before use.

Breakpoint method: grid-search profile least-squares for a continuous
piecewise-linear ("hinge") model
    y = b0 + b1*x + b2*max(x-bp,0)
scanning bp over a fine grid spanning the observed x range, selecting the
bp minimizing residual sum of squares (a standard, transparent alternative
to iterative Muggeo segmented regression, well suited to "does the slope
flatten past some x value"). Bootstrap CI on bp: resample sites with
replacement, refit the whole grid search on each resample, collect the
distribution of best-fit bp.

Validation (must pass before trusting real-data results): simulate n=81
synthetic (x,y) pairs with a KNOWN breakpoint at x=2.0 (matching the
project's own hypothesized value) -- declining slope for x<2, flat for
x>=2, realistic noise -- and confirm the point estimate is close to 2.0
and the bootstrap CI covers 2.0.

Reads extension/axes81/tables/axes81_1c_levels.csv,
extension/axes81/tables/axes81_per_site_year.csv.
Writes extension/axes81/tables/axes81_2d_phase_sd_distribution.csv,
extension/axes81/tables/axes81_2d_breakpoint.csv,
extension/axes81/tables/axes81_2d_breakpoint_validation.csv,
extension/axes81/figures/axes81_phase_sd_vs_A1_breakpoint.png,
extension/axes81/figures/axes81_phase_sd_map.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "extension" / "axes81" / "tables"
FIG = ROOT / "extension" / "axes81" / "figures"

N_BOOT = 2000
SEED = 20260901
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999", "#332288", "#AA4499"]


def fit_hinge_ssr(x, y, bp):
    hinge = np.maximum(x - bp, 0)
    X = np.column_stack([np.ones_like(x), x, hinge])
    coef, res, rank, sv = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ coef
    ssr = np.sum((y - yhat) ** 2)
    return ssr, coef


def grid_search_breakpoint(x, y, n_grid=300):
    lo, hi = np.percentile(x, [5, 95])
    grid = np.linspace(lo, hi, n_grid)
    ssrs = np.array([fit_hinge_ssr(x, y, bp)[0] for bp in grid])
    best_idx = np.argmin(ssrs)
    best_bp = grid[best_idx]
    ssr, coef = fit_hinge_ssr(x, y, best_bp)
    return best_bp, coef, ssr


def bootstrap_breakpoint_ci(x, y, n_boot=N_BOOT, seed=SEED, n_grid=200):
    rng = np.random.default_rng(seed)
    n = len(x)
    boot_bp = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        bp, _, _ = grid_search_breakpoint(x[idx], y[idx], n_grid=n_grid)
        boot_bp[i] = bp
    lo, hi = np.nanpercentile(boot_bp, [2.5, 97.5])
    return lo, hi, boot_bp


def validate_on_synthetic():
    print("=== 2d validation: breakpoint method on synthetic known-bp=2.0 data ===")
    rng = np.random.default_rng(1)
    n = 81
    x = rng.uniform(0.3, 6.0, n)
    true_bp = 2.0
    slope_before = -3.0
    y = np.where(x < true_bp, 10 + slope_before * x, 10 + slope_before * true_bp) + rng.normal(0, 1.0, n)
    bp, coef, ssr = grid_search_breakpoint(x, y)
    lo, hi, _ = bootstrap_breakpoint_ci(x, y, n_boot=N_BOOT)
    covers = lo <= true_bp <= hi
    close = abs(bp - true_bp) < 0.5
    print(f"  true_bp=2.0  recovered_bp={bp:.3f}  bootstrap_CI=[{lo:.3f},{hi:.3f}]  "
          f"covers_true={covers}  close_to_true={close}")
    print(f"  {'PASS' if (covers and close) else 'FAIL'} -- {'proceeding to real data' if (covers and close) else 'STOPPING, method not trustworthy'}")
    return covers and close, dict(true_bp=true_bp, recovered_bp=bp, ci_lo=lo, ci_hi=hi, covers=covers, close=close)


def main():
    ok, val = validate_on_synthetic()
    pd.DataFrame([val]).to_csv(OUT / "axes81_2d_breakpoint_validation.csv", index=False)
    if not ok:
        print("VALIDATION FAILED -- not applying this method to real data.")
        return

    levels = pd.read_csv(OUT / "axes81_1c_levels.csv")
    peryear = pd.read_csv(OUT / "axes81_per_site_year.csv")
    mean_A1 = peryear.groupby("site_id")["A1"].mean().rename("mean_A1")
    df = levels.merge(mean_A1, on="site_id").dropna(subset=["phase_sd_days", "mean_A1"])
    df["abs_lat"] = df["pixel_lat"].abs()
    n = len(df)
    print(f"\nn sites with valid phase_sd_days = {n}")

    # ---- distribution ----
    print("\n=== 2d: phase circular SD (days) distribution, 81 sites ===")
    sd = df["phase_sd_days"]
    print(f"  median={sd.median():.2f}  IQR=[{sd.quantile(0.25):.2f},{sd.quantile(0.75):.2f}]  "
          f"range=[{sd.min():.2f},{sd.max():.2f}]")
    n_approx_fail = int((~df["small_dispersion_approx_ok"]).sum())
    print(f"  sites where small-dispersion approximation fails (>5% relative to exact sqrt(-2lnR)): {n_approx_fail}/{n}")
    low_R = df[df["phase_R"] < 0.8]
    print(f"  sites with R<0.8 (flagged per constraint 0a): {len(low_R)}/{n} -> {low_R.site_id.tolist()}")
    df.to_csv(OUT / "axes81_2d_phase_sd_distribution.csv", index=False)

    # ---- breakpoint vs A1 ----
    print("\n=== 2d: breakpoint, phase_sd_days ~ A1 ===")
    x, y = df["mean_A1"].to_numpy(), df["phase_sd_days"].to_numpy()
    bp, coef, ssr = grid_search_breakpoint(x, y)
    lo, hi, boot_dist = bootstrap_breakpoint_ci(x, y)
    print(f"  breakpoint A1 = {bp:.3f}  95% CI=[{lo:.3f},{hi:.3f}]")
    print(f"  slope before bp = {coef[1]:.3f} days/degC, slope after bp = {coef[1]+coef[2]:.3f} days/degC")
    r_lat = df["phase_sd_days"].corr(df["abs_lat"])
    print(f"  corr(phase_sd_days, abs_lat) = {r_lat:.3f}")

    pd.DataFrame([dict(predictor="A1", breakpoint=bp, ci_lo=lo, ci_hi=hi,
                        slope_before=coef[1], slope_after=coef[1] + coef[2], ssr=ssr,
                        corr_with_abs_lat=r_lat)]).to_csv(OUT / "axes81_2d_breakpoint.csv", index=False)

    # ---- figure: phase_sd_days vs A1 with fitted breakpoint ----
    fig, ax = plt.subplots(figsize=(7, 6))
    for i, (region, g) in enumerate(df.groupby("region")):
        ax.scatter(g["mean_A1"], g["phase_sd_days"], color=OKABE_ITO[i % len(OKABE_ITO)], s=40, label=region)
    xs = np.linspace(x.min(), x.max(), 200)
    hinge = np.maximum(xs - bp, 0)
    yhat = coef[0] + coef[1] * xs + coef[2] * hinge
    ax.plot(xs, yhat, "k-", lw=2, label=f"fitted hinge (bp={bp:.2f})")
    ax.axvline(bp, color="grey", ls="--", lw=1)
    ax.axvspan(lo, hi, color="grey", alpha=0.15, label="breakpoint 95% CI")
    ax.set_xlabel("mean A1 (degC)")
    ax.set_ylabel("phase circular SD (days)")
    ax.set_title(f"Axes81: phase timing precision vs seasonal amplitude, 81 sites (bp={bp:.2f} [{lo:.2f},{hi:.2f}])")
    ax.legend(fontsize=6, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "axes81_phase_sd_vs_A1_breakpoint.png", dpi=150)
    print("\nWrote", FIG / "axes81_phase_sd_vs_A1_breakpoint.png")

    # ---- global map of phase circular SD ----
    fig, ax = plt.subplots(figsize=(11, 6))
    sca = ax.scatter(df["pixel_lon"], df["pixel_lat"], c=df["phase_sd_days"], cmap="viridis", s=60,
                      edgecolor="black", linewidth=0.3)
    cbar = fig.colorbar(sca, ax=ax)
    cbar.set_label("phase circular SD (days)")
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_title("Axes81: global distribution of phase circular SD, 81 sites")
    fig.tight_layout()
    fig.savefig(FIG / "axes81_phase_sd_map.png", dpi=150)
    print("Wrote", FIG / "axes81_phase_sd_map.png")
    print("\nWrote all Section 2d tables to", OUT)


if __name__ == "__main__":
    main()
