"""
Axes81 Check A: is the amplitude (A1) trend real, or is AXES81's naive
full-record vs. 1982-2006 slope divergence (0.0017 vs 0.0033 degC/yr, the
latter roughly double the former) actually the signature of an unmodelled
negative step at the documented 1 Jan 2007 OISST processing change (and
possibly a second at the 1 Oct 2021 ACSPO/VIIRS switch)? AXES81's own
I^2->0% argument for "no artefact" is invalid on its own terms (a shorter,
noisier window widens every site's per-site CI, which mechanically shrinks
DerSimonian-Laird's between-site heterogeneity estimate regardless of
whether real heterogeneity exists) and is retracted here regardless of
this check's own verdict.

NEW estimator (not previously used in this project): an explicit
trend-plus-step OLS model,
    A1(year) = b0 + b1*year_centered + b2*I(year>=2007) [+ b3*I(year>=2022)]
validated against synthetic data with KNOWN b1 and step magnitude(s) before
being trusted on real A1 series (validate_synthetic() below). year is
centered (year-2003) purely for bootstrap numerical conditioning; this
does not change b1 or the step coefficients.

Reuses A1 per-site-year values directly from AXES81's own validated table
(axes81_per_site_year.csv) -- no re-extraction of raw SST needed here.
Reuses lib.trends.apply_fdr (BH, unmodified) and e4.dersimonian_laird
(unmodified) for the pooled slope comparison in A3.

Model comparison (A4) uses BIC as primary (stated reason: n=25-44 annual
points, a small-sample "is there a true step" identification question
where BIC's stronger parameter penalty is the more standard choice than
AIC's prediction-oriented penalty); AIC is reported alongside for
completeness, not as the deciding criterion.

Reads extension/axes81/tables/axes81_per_site_year.csv,
extension/tables/taskE1_site_selection.csv.
Writes extension/axes81/checks/tables/checkA_*.csv,
extension/axes81/checks/figures/checkA_step_magnitude_by_region.png.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "extension" / "scripts"))
import importlib.util
spec_e4 = importlib.util.spec_from_file_location("e4", ROOT / "extension" / "scripts" / "16_taskE4_distributional_analysis.py")
e4 = importlib.util.module_from_spec(spec_e4)
spec_e4.loader.exec_module(e4)

from lib.trends import apply_fdr  # noqa: E402

TAB = ROOT / "extension" / "tables"
AX = ROOT / "extension" / "axes81" / "tables"
OUT = ROOT / "extension" / "axes81" / "checks" / "tables"
FIG = ROOT / "extension" / "axes81" / "checks" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

CENTER_YEAR = 2003
N_BOOT = 5000
SEED = 20260901
CUTOFF_YEAR = 2006
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999", "#332288", "#AA4499"]


def design_matrix(years, step_years):
    yc = years.astype(float) - CENTER_YEAR
    cols = [np.ones_like(yc), yc]
    for sy in step_years:
        cols.append((years >= sy).astype(float))
    return np.column_stack(cols)


def fit_step_model(years, values, step_years):
    X = design_matrix(years, step_years)
    n, k = X.shape
    coef, ssr_arr, rank, sv = np.linalg.lstsq(X, values, rcond=None)
    yhat = X @ coef
    resid = values - yhat
    ssr = np.sum(resid ** 2)
    sigma2 = ssr / n
    ll = -n / 2 * (np.log(2 * np.pi * sigma2) + 1) if sigma2 > 0 else -np.inf
    aic = 2 * (k + 1) - 2 * ll
    bic = np.log(n) * (k + 1) - 2 * ll
    r2 = 1 - ssr / np.sum((values - values.mean()) ** 2)
    return dict(coef=coef, aic=aic, bic=bic, r2=r2, n=n, k=k, ssr=ssr)


def bootstrap_step_model(years, values, step_years, n_boot=N_BOOT, seed=SEED):
    n = len(years)
    rng = np.random.default_rng(seed)
    fit0 = fit_step_model(years, values, step_years)
    k = len(fit0["coef"])
    boot = np.full((n_boot, k), np.nan)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        yrs_b, val_b = years[idx], values[idx]
        X = design_matrix(yrs_b, step_years)
        if np.linalg.matrix_rank(X) < X.shape[1]:
            continue
        coef, *_ = np.linalg.lstsq(X, val_b, rcond=None)
        boot[i] = coef
    los = np.nanpercentile(boot, 2.5, axis=0)
    his = np.nanpercentile(boot, 97.5, axis=0)
    return fit0["coef"], los, his, fit0


def validate_synthetic():
    print("=== Check A validation: trend+step model on synthetic known-answer data ===")
    rng = np.random.default_rng(7)
    years = np.arange(1982, 2026)
    all_pass = True

    # one-step case
    b1_true, b2_true, sigma = 0.0025, -0.05, 0.08
    yc = years.astype(float) - CENTER_YEAR
    y = 3.0 + b1_true * yc + b2_true * (years >= 2007).astype(float) + rng.normal(0, sigma, len(years))
    coef, los, his, fit0 = bootstrap_step_model(years, y, [2007])
    b1_hat, b2_hat = coef[1], coef[2]
    b1_cov = los[1] <= b1_true <= his[1]
    b2_cov = los[2] <= b2_true <= his[2]
    close1 = abs(b1_hat - b1_true) < 0.001
    close2 = abs(b2_hat - b2_true) < 0.03
    print(f"  one-step: true b1={b1_true} b2={b2_true} | recovered b1={b1_hat:.5f} [{los[1]:.5f},{his[1]:.5f}] "
          f"b2={b2_hat:.4f} [{los[2]:.4f},{his[2]:.4f}]")
    print(f"    b1 covers={b1_cov} close={close1}  b2 covers={b2_cov} close={close2}  "
          f"{'PASS' if (b1_cov and close1 and b2_cov and close2) else 'FAIL'}")
    all_pass = all_pass and b1_cov and close1 and b2_cov and close2

    # two-step case
    b3_true = -0.03
    y2 = 3.0 + b1_true * yc + b2_true * (years >= 2007).astype(float) + b3_true * (years >= 2022).astype(float) \
         + rng.normal(0, sigma, len(years))
    coef2, los2, his2, fit02 = bootstrap_step_model(years, y2, [2007, 2022])
    b1_hat2, b2_hat2, b3_hat2 = coef2[1], coef2[2], coef2[3]
    checks = [
        (los2[1] <= b1_true <= his2[1], abs(b1_hat2 - b1_true) < 0.001),
        (los2[2] <= b2_true <= his2[2], abs(b2_hat2 - b2_true) < 0.04),
        (los2[3] <= b3_true <= his2[3], abs(b3_hat2 - b3_true) < 0.05),
    ]
    print(f"  two-step: true b1={b1_true} b2={b2_true} b3={b3_true} | recovered "
          f"b1={b1_hat2:.5f} b2={b2_hat2:.4f} b3={b3_hat2:.4f}")
    two_step_pass = all(c and cl for c, cl in checks)
    print(f"    coverage+closeness per coef: {checks}  {'PASS' if two_step_pass else 'FAIL'}")
    all_pass = all_pass and two_step_pass

    print(f"\nOVERALL VALIDATION: {'PASS -- proceeding to real data' if all_pass else 'FAIL -- STOPPING'}")
    return all_pass


def main():
    ok = validate_synthetic()
    if not ok:
        print("Validation failed; not applying this estimator to real data.")
        return

    peryear = pd.read_csv(AX / "axes81_per_site_year.csv")
    sites = pd.read_csv(TAB / "taskE1_site_selection.csv")

    rows = []
    for row in sites.itertuples():
        t0 = time.time()
        site_id = row.site_id
        g = peryear[peryear.site_id == site_id].sort_values("year")
        years, A1 = g["year"].to_numpy(), g["A1"].to_numpy()
        if len(years) < 15:
            continue

        # one-step model (primary)
        coef1, lo1, hi1, fit1 = bootstrap_step_model(years, A1, [2007])
        # two-step model
        coef2, lo2, hi2, fit2 = bootstrap_step_model(years, A1, [2007, 2022])
        # trend-only model (naive full record)
        coef0, lo0, hi0, fit0 = bootstrap_step_model(years, A1, [])
        # pre-2007-only trend (no step term, just the sub-series)
        mask_pre = years <= CUTOFF_YEAR
        if mask_pre.sum() >= 10:
            coefP, loP, hiP, fitP = bootstrap_step_model(years[mask_pre], A1[mask_pre], [])
        else:
            coefP = lo1_p = hi1_p = np.array([np.nan, np.nan])
            loP = hiP = np.array([np.nan, np.nan])

        rows.append(dict(
            site_id=site_id, region=row.region, n_years=len(years),
            naive_b1=coef0[1], naive_b1_lo=lo0[1], naive_b1_hi=hi0[1],
            pre2007_b1=coefP[1], pre2007_b1_lo=loP[1], pre2007_b1_hi=hiP[1],
            step1_b1=coef1[1], step1_b1_lo=lo1[1], step1_b1_hi=hi1[1],
            step1_b2=coef1[2], step1_b2_lo=lo1[2], step1_b2_hi=hi1[2],
            step2_b1=coef2[1], step2_b1_lo=lo2[1], step2_b1_hi=hi2[1],
            step2_b2=coef2[2], step2_b2_lo=lo2[2], step2_b2_hi=hi2[2],
            step2_b3=coef2[3], step2_b3_lo=lo2[3], step2_b3_hi=hi2[3],
            aic_trendonly=fit0["aic"], bic_trendonly=fit0["bic"],
            aic_step1=fit1["aic"], bic_step1=fit1["bic"],
            aic_step2=fit2["aic"], bic_step2=fit2["bic"],
        ))
        if row.Index % 20 == 0:
            print(f"{site_id}: naive_b1={coef0[1]:.5f} step1_b1={coef1[1]:.5f} step1_b2={coef1[2]:.4f} "
                  f"({time.time()-t0:.2f}s)")

    df = pd.DataFrame(rows)

    # FDR on step1_b2 significance (CI-based: "significant" = CI excludes zero)
    df["step1_b2_sig"] = (df["step1_b2_lo"] > 0) | (df["step1_b2_hi"] < 0)
    # approximate p from bootstrap CI for BH: use fraction of boot dist on the zero side x2 is not stored;
    # instead use CI-exclusion directly with BH applied to a proxy p derived from CI width (documented, not hidden)
    from scipy.stats import norm
    se_proxy = (df["step1_b2_hi"] - df["step1_b2_lo"]) / (2 * 1.959963985)
    z = (df["step1_b2"] / se_proxy.replace(0, np.nan)).to_numpy()
    p_proxy = 2 * (1 - norm.cdf(np.abs(z)))
    reject, p_adj = apply_fdr(p_proxy)
    df["step1_b2_p_normal_approx"] = p_proxy
    df["step1_b2_p_fdr"] = p_adj
    df["step1_b2_fdr_significant"] = reject

    df.to_csv(OUT / "checkA_per_site_step_models.csv", index=False)

    print("\n=== A2: distribution of step1_b2 (2007 step, degC) across 81 sites ===")
    print(f"  mean={df.step1_b2.mean():.4f}  median={df.step1_b2.median():.4f}  "
          f"sd={df.step1_b2.std():.4f}  n_negative={int((df.step1_b2 < 0).sum())}  "
          f"n_positive={int((df.step1_b2 > 0).sum())}  n_sig_fdr={int(df.step1_b2_fdr_significant.sum())}/{len(df)}")
    print("  by region (mean step1_b2, n_negative/n_total):")
    for region, g in df.groupby("region"):
        print(f"    {region:38s} mean={g.step1_b2.mean():+.4f}  neg={int((g.step1_b2<0).sum())}/{len(g)}")

    print("\n=== A2: distribution of step2_b3 (2022 step, degC) across 81 sites ===")
    print(f"  mean={df.step2_b3.mean():.4f}  median={df.step2_b3.median():.4f}  "
          f"n_negative={int((df.step2_b3 < 0).sum())}  n_positive={int((df.step2_b3 > 0).sum())}")

    print("\n=== A4: model comparison, BIC (primary) and AIC (secondary) ===")
    df["bic_best"] = df[["bic_trendonly", "bic_step1", "bic_step2"]].idxmin(axis=1)
    df["aic_best"] = df[["aic_trendonly", "aic_step1", "aic_step2"]].idxmin(axis=1)
    print("  BIC prefers:", df["bic_best"].value_counts().to_dict())
    print("  AIC prefers:", df["aic_best"].value_counts().to_dict())

    # ---- A3: pooled comparison of b1 estimators ----
    print("\n=== A3: pooled b1 (random-effects), naive vs pre2007-only vs step-adjusted ===")
    a3_rows = []
    for label, b1col, locol, hicol in [
        ("naive_full_record", "naive_b1", "naive_b1_lo", "naive_b1_hi"),
        ("pre2007_only", "pre2007_b1", "pre2007_b1_lo", "pre2007_b1_hi"),
        ("step_adjusted_1step", "step1_b1", "step1_b1_lo", "step1_b1_hi"),
        ("step_adjusted_2step", "step2_b1", "step2_b1_lo", "step2_b1_hi"),
    ]:
        eff = df[b1col].to_numpy()
        se = ((df[hicol] - df[locol]) / (2 * 1.959963985)).to_numpy()
        var = se ** 2
        valid = np.isfinite(eff) & np.isfinite(var) & (var > 0)
        res = e4.dersimonian_laird(eff[valid], var[valid])
        print(f"  {label:22s} n={int(valid.sum())} pooled={res['pooled']:+.5f} "
              f"CI=[{res['ci'][0]:+.5f},{res['ci'][1]:+.5f}]  tau2={res['tau2']:.6f}  I2={res['I2']:.1f}%")
        a3_rows.append(dict(label=label, n=int(valid.sum()), pooled=res["pooled"], ci_lo=res["ci"][0],
                             ci_hi=res["ci"][1], tau2=res["tau2"], I2=res["I2"]))
    pd.DataFrame(a3_rows).to_csv(OUT / "checkA_pooled_b1_comparison.csv", index=False)

    # ---- figure: step magnitude distribution by region ----
    fig, ax = plt.subplots(figsize=(9, 6))
    regions_sorted = df.groupby("region")["step1_b2"].mean().sort_values().index
    for i, region in enumerate(regions_sorted):
        g = df[df.region == region]
        ax.scatter(g["step1_b2"], [i] * len(g), color=OKABE_ITO[i % len(OKABE_ITO)], s=40, alpha=0.8)
        ax.scatter(g["step1_b2"].mean(), i, color="black", marker="D", s=60, zorder=5)
    ax.axvline(0, color="grey", ls="--", lw=1)
    ax.set_yticks(range(len(regions_sorted)))
    ax.set_yticklabels(regions_sorted, fontsize=8)
    ax.set_xlabel("2007 step magnitude, b2 (degC)")
    ax.set_title("Check A: per-site 2007 step magnitude in A1, by region\n(colored dots=sites, black diamond=region mean)")
    fig.tight_layout()
    fig.savefig(FIG / "checkA_step_magnitude_by_region.png", dpi=150)
    print("\nWrote", FIG / "checkA_step_magnitude_by_region.png")
    print("Wrote", OUT / "checkA_per_site_step_models.csv")
    print("Wrote", OUT / "checkA_pooled_b1_comparison.csv")


if __name__ == "__main__":
    main()
