"""
Task E5: the global 2007-artefact confirmation test. Distribution of
changepoint years across all 81 sites for lag1_ac, annual residual
variance, and A1 (the test that resolves Task G's one open question).

Figures: histogram of changepoint years (3 panels: lag1_ac, residual
variance, A1) and a world map of sites coloured by changepoint year
(2 panels: lag1_ac, A1).

Reads extension/tables/taskE3_site_metrics.csv.
Writes extension/tables/taskE5_changepoint_distribution.csv,
extension/figures/taskE5_changepoint_histograms.png,
extension/figures/taskE5_changepoint_worldmaps.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "extension" / "tables"
FIG = ROOT / "extension" / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def main():
    sites = pd.read_csv(TAB / "taskE3_site_metrics.csv")

    summary_rows = []
    for metric, col in [("lag1_ac", "changepoint_lag1ac"), ("residual_variance", "changepoint_residvar"),
                          ("A1", "changepoint_A1")]:
        vals = sites[col].dropna()
        n_2007 = int((vals == 2007).sum())
        n_2022 = int((vals == 2022).sum())
        pct_2007 = 100 * n_2007 / len(vals) if len(vals) else np.nan
        pct_2022 = 100 * n_2022 / len(vals) if len(vals) else np.nan
        summary_rows.append(dict(metric=metric, n_sites=len(vals), n_at_2007=n_2007, pct_at_2007=pct_2007,
                                  n_at_2022=n_2022, pct_at_2022=pct_2022,
                                  median_changepoint=vals.median(), min_cp=vals.min(), max_cp=vals.max()))
        print(f"{metric}: {n_2007}/{len(vals)} ({pct_2007:.1f}%) at 2007, "
              f"{n_2022}/{len(vals)} ({pct_2022:.1f}%) at 2022, median={vals.median():.0f}")

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(TAB / "taskE5_changepoint_distribution.csv", index=False)
    print("\nWrote", TAB / "taskE5_changepoint_distribution.csv")

    # ---- Histograms ----
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), sharey=False)
    for ax, (metric, col) in zip(axes, [("lag1_ac", "changepoint_lag1ac"),
                                          ("residual_variance", "changepoint_residvar"),
                                          ("A1", "changepoint_A1")]):
        vals = sites[col].dropna()
        bins = np.arange(1985, 2026, 5)
        ax.hist(vals, bins=bins, color="#0072B2", edgecolor="white")
        ax.axvline(2007, color="#D55E00", lw=1.5, ls="--", label="2007")
        ax.axvline(2022, color="#E69F00", lw=1.5, ls="--", label="2021-10-01 (ACSPO/VIIRS)")
        ax.set_xlabel("changepoint year")
        ax.set_ylabel("number of sites")
        ax.set_title(f"{metric} (n={len(vals)})")
        ax.legend(fontsize=7)
    fig.suptitle("Task E5: distribution of changepoint years across 81 global reef sites")
    fig.tight_layout()
    fig.savefig(FIG / "taskE5_changepoint_histograms.png", dpi=150)
    print("Wrote", FIG / "taskE5_changepoint_histograms.png")

    # ---- World maps ----
    fig, axes = plt.subplots(2, 1, figsize=(13, 10))
    for ax, (metric, col) in zip(axes, [("lag1_ac", "changepoint_lag1ac"), ("A1", "changepoint_A1")]):
        sub = sites.dropna(subset=[col])
        lon_plot = sub["pixel_lon"].apply(lambda x: x - 360 if x > 180 else x)
        sc = ax.scatter(lon_plot, sub["pixel_lat"], c=sub[col], cmap="RdYlBu_r",
                         vmin=1987, vmax=2022, s=45, edgecolor="k", linewidth=0.3)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-40, 40)
        ax.set_xlabel("longitude")
        ax.set_ylabel("latitude")
        ax.set_title(f"Changepoint year: {metric}")
        ax.axhline(0, color="grey", lw=0.5)
        cb = fig.colorbar(sc, ax=ax, label="changepoint year")
    fig.tight_layout()
    fig.savefig(FIG / "taskE5_changepoint_worldmaps.png", dpi=150)
    print("Wrote", FIG / "taskE5_changepoint_worldmaps.png")


if __name__ == "__main__":
    main()
