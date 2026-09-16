"""
Assembles output/sensitivity.md from the numbers already produced by the
pipeline (no new modeling here, just comparison and write-up):
  - OISST vs CoralTemp: M, A1, phase_doy, and trend slope/p, at the two
    dual-product sites (FL_Keys_Upper, N_Red_Sea_Aqaba), over the years
    both products cover in common.
  - 1x1 (single pixel) vs 3x3 (box mean), OISST, at every site where the
    3x3 box passed the land-mask check (i.e. has both extractions in
    harmonic_fits.csv).
  - Colwell bin width sensitivity: summary of P range across the three bin
    widths, on the detrended series, per site (from colwell.csv).
  - Cue-window offset/width sensitivity: range of rho_magnitude across the
    3x3=9 offset/width combinations relative to the default, per site (from
    cue_reliability_sensitivity.csv + the default rows in cue_reliability.csv).
  - Harmonic order: AIC comparison (1 vs 2 vs 3 harmonics) already computed
    in harmonic_order_aic.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.trends import trend_test  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
OUT = ROOT / "audit"
OUT.mkdir(parents=True, exist_ok=True)

DUAL_SITES = ["FL_Keys_Upper", "N_Red_Sea_Aqaba"]


def section_oisst_vs_coraltemp(fits: pd.DataFrame) -> str:
    lines = ["## OISST v2.1 vs CoralTemp v3.1 (dual-product sites)\n"]
    for site in DUAL_SITES:
        o = fits[(fits.site == site) & (fits["product"] == "OISST_v2.1") & (fits.extraction == "single_pixel") & (~fits.excluded_low_coverage)]
        c = fits[(fits.site == site) & (fits["product"] == "CoralTemp_v3.1") & (fits.extraction == "single_pixel") & (~fits.excluded_low_coverage)]
        if len(o) == 0 or len(c) == 0:
            lines.append(f"### {site}\nInsufficient valid years in one of the two products; see harmonic_fits.csv.\n")
            continue
        common_years = sorted(set(o.year) & set(c.year))
        o_c = o[o.year.isin(common_years)].sort_values("year")
        c_c = c[c.year.isin(common_years)].sort_values("year")

        lines.append(f"### {site} ({len(common_years)} years in common: {min(common_years)}-{max(common_years)})\n")
        for metric in ["M", "A1", "phase_doy"]:
            o_mean, c_mean = o_c[metric].mean(), c_c[metric].mean()
            diff = o_mean - c_mean
            lines.append(f"- **{metric}**: OISST mean = {o_mean:.3f}, CoralTemp mean = {c_mean:.3f}, difference = {diff:+.3f}")

        t_o = trend_test(o_c["year"].to_numpy(), o_c["M"].to_numpy())
        t_c = trend_test(c_c["year"].to_numpy(), c_c["M"].to_numpy())
        lines.append(f"- **M trend (Theil-Sen)**: OISST slope = {t_o['slope']:.4f} degC/yr (p_corrected={t_o['p_corrected']:.4f}); "
                      f"CoralTemp slope = {t_c['slope']:.4f} degC/yr (p_corrected={t_c['p_corrected']:.4f})")
        same_sign = np.sign(t_o['slope']) == np.sign(t_c['slope'])
        lines.append(f"- Trend direction consistent between products: **{same_sign}**\n")
    return "\n".join(lines)


def section_1x1_vs_3x3(fits: pd.DataFrame) -> str:
    lines = ["## Single pixel vs 3x3 box mean (OISST v2.1)\n"]
    o = fits[(fits["product"] == "OISST_v2.1") & (~fits.excluded_low_coverage)]
    sites_with_3x3 = sorted(o[o.extraction == "3x3_mean"].site.unique())
    if not sites_with_3x3:
        lines.append("No sites had a usable 3x3 box (see land-mask check in lib/sites.py).\n")
        return "\n".join(lines)
    for site in sites_with_3x3:
        s1 = o[(o.site == site) & (o.extraction == "single_pixel")].sort_values("year")
        s3 = o[(o.site == site) & (o.extraction == "3x3_mean")].sort_values("year")
        common = sorted(set(s1.year) & set(s3.year))
        s1c, s3c = s1[s1.year.isin(common)], s3[s3.year.isin(common)]
        diffs = {m: (s1c[m].to_numpy() - s3c[m].to_numpy()) for m in ["M", "A1"]}
        lines.append(f"- **{site}** (n={len(common)} yr): mean|1x1-3x3| M = {np.nanmean(np.abs(diffs['M'])):.3f} degC, "
                      f"A1 = {np.nanmean(np.abs(diffs['A1'])):.3f} degC")
    return "\n".join(lines)


def section_colwell_bins(colwell: pd.DataFrame) -> str:
    lines = ["## Colwell predictability P: bin-width sensitivity (detrended series)\n"]
    cw = colwell[colwell.series == "detrended"]
    summary = cw.groupby(["site", "bin_width"])["P"].mean().unstack("bin_width")
    lines.append(summary.round(3).to_markdown())
    spread = (summary.max(axis=1) - summary.min(axis=1))
    lines.append(f"\nMean P range across bin widths (0.5 vs 1.0 vs 2.0 degC), averaged over sites: {spread.mean():.3f}")
    lines.append("P is bin-dependent by construction (this is the standard criticism of the Colwell index); "
                  "site rankings and within-site trends should be read from a single fixed bin width, not from P's absolute value across widths.\n")
    return "\n".join(lines)


def section_cue_sensitivity(cue_default: pd.DataFrame, cue_sens: pd.DataFrame) -> str:
    lines = ["## Cue-window offset/width sensitivity (rho_magnitude)\n"]
    if len(cue_sens) == 0:
        lines.append("No sensitivity records found.\n")
        return "\n".join(lines)
    all_rho = pd.concat([
        cue_default[["site", "offset_days", "width_days", "rho_magnitude"]],
        cue_sens[["site", "offset_days", "width_days", "rho_magnitude"]],
    ])
    spread = all_rho.groupby("site")["rho_magnitude"].agg(["min", "max", "mean", "std"])
    lines.append(spread.round(3).to_markdown())
    lines.append(f"\nAcross all 9 offset x width combinations tested (offsets 60/90/120 d, widths 15/30/45 d), "
                 f"mean within-site range of rho_magnitude: {(spread['max']-spread['min']).mean():.3f}\n")
    return "\n".join(lines)


def section_harmonic_order(aic: pd.DataFrame) -> str:
    lines = ["## Harmonic order (1 vs 2 vs 3) AIC comparison\n"]
    if len(aic) == 0:
        lines.append("No AIC records found.\n")
        return "\n".join(lines)
    summary = aic.groupby("n_harmonics")["aic"].agg(["mean", "median", "std", "count"])
    lines.append(summary.round(2).to_markdown())
    best = summary["mean"].idxmin()
    lines.append(f"\nLowest mean AIC across all site-years: n_harmonics={best}.\n")
    return "\n".join(lines)


def main():
    fits = pd.read_csv(PROC / "harmonic_fits.csv")
    colwell = pd.read_csv(PROC / "colwell.csv")
    aic = pd.read_csv(PROC / "harmonic_order_aic.csv")
    cue_default = pd.read_csv(PROC / "cue_reliability.csv")
    cue_default = cue_default[cue_default.get("is_default", True) == True] if "rho_magnitude" in cue_default.columns else cue_default
    cue_sens = pd.read_csv(PROC / "cue_reliability_sensitivity.csv")

    sections = [
        "# Sensitivity analysis\n",
        section_oisst_vs_coraltemp(fits),
        section_1x1_vs_3x3(fits),
        section_colwell_bins(colwell),
        section_cue_sensitivity(cue_default, cue_sens),
        section_harmonic_order(aic),
    ]
    text = "\n\n".join(sections)
    (OUT / "sensitivity.md").write_text(text)
    print("Wrote", OUT / "sensitivity.md")


if __name__ == "__main__":
    main()
