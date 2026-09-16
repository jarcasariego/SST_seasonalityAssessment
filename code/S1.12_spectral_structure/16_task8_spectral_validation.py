"""
Task 8: confirm the spectral-slope failure reported in results.md (beta
unreliable -- fit R2 < 0.5 -- at all 243 site-windows, mean R2=0.10) is a
real property of the data, not a bug in lib.spectral.spectral_slope().

8a: validate spectral_slope() against synthetic series with a KNOWN,
EXACT spectral exponent, generated directly in the frequency domain
(magnitude |X_k| ~ f_k^(-beta/2), random phase, real via irfft) rather than
via AR(1) -- AR(1) is only APPROXIMATELY a power law (it's Lorentzian, flat
below its own decorrelation frequency), so it would not give a clean,
unambiguous ground truth to check the log-log slope fit against. The
frequency-domain method gives an exact power-law spectrum by construction,
letting spectral_slope()'s recovery be checked against a real known answer.
Tests white noise (beta=0) and red noise (beta=2, i.e. power ~ 1/f^2, the
convention lib/spectral.py's own docstring states: "beta>0 means power
decreasing with frequency ... matching the usual 1/f^beta convention").

8b: if 8a passes, the failure is real -- produce one diagnostic figure
(binned periodogram, log-log, 3 representative real sites) to show WHY,
saved to audit/figures/ (NOT the manuscript figure directory).

Reads audit/processed_corrected/harmonic_residuals.csv for the diagnostic
figure only (8b); 8a is fully synthetic, no real data involved.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.spectral import spectral_slope  # noqa: E402

PROC = ROOT / "audit" / "processed_corrected"
OUT = ROOT / "audit"
FIGOUT = OUT / "figures"
FIGOUT.mkdir(parents=True, exist_ok=True)

OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]


def make_power_law_series(rng, n, beta, dt_days=1.0):
    """Exact power-law noise: |FFT|^2 ~ f^(-beta) by construction (random
    phase, real via irfft). beta>0 -> power falls with frequency (red)."""
    freqs = np.fft.rfftfreq(n, d=dt_days)
    mag = np.zeros_like(freqs)
    nonzero = freqs > 0
    mag[nonzero] = freqs[nonzero] ** (-beta / 2.0)
    mag[~nonzero] = 0.0  # no DC component
    phases = rng.uniform(0, 2 * np.pi, size=len(freqs))
    phases[0] = 0.0
    if n % 2 == 0:
        phases[-1] = 0.0
    X = mag * np.exp(1j * phases)
    x = np.fft.irfft(X, n=n)
    return x


def main():
    results = []

    print("=== 8a. spectral_slope() recovery on synthetic power-law series ===")
    # NOTE on the pass criterion: for a TRULY FLAT (white, beta=0) spectrum,
    # a correctly-working log-log OLS fit should recover slope~0 but will
    # necessarily have LOW R^2 -- there is no real log-power/log-frequency
    # relationship to explain, only residual per-bin sampling noise around a
    # flat true line, so a low R^2 there is the mathematically correct
    # behavior, not evidence of a broken fit. High R^2 is only the right
    # expectation when the true spectrum actually has a slope (red noise).
    # This distinction turned out to matter (see white-noise result below)
    # and is itself relevant to Task 8c's interpretation.
    N = 5478  # 15 years of daily data, matching the pipeline's actual window length
    N_REPS = 30
    for beta_true, label, expect_high_r2 in [
        (0.0, "white noise (beta=0)", False),
        (2.0, "red noise (beta=2, 1/f^2)", True),
    ]:
        betas_recovered, r2s = [], []
        for i in range(N_REPS):
            rng = np.random.default_rng(1000 + i)
            x = make_power_law_series(rng, N, beta_true)
            beta_hat, r2, n_freq = spectral_slope(x, dt_days=1.0, period_band_days=(10, 730))
            betas_recovered.append(beta_hat)
            r2s.append(r2)
        betas_recovered, r2s = np.array(betas_recovered), np.array(r2s)
        mean_beta, sd_beta = np.nanmean(betas_recovered), np.nanstd(betas_recovered)
        mean_r2 = np.nanmean(r2s)
        beta_ok = np.isclose(mean_beta, beta_true, atol=0.15)
        r2_ok = (mean_r2 > 0.9) if expect_high_r2 else (mean_r2 < 0.5)
        passed = beta_ok and r2_ok
        print(f"[{'PASS' if passed else 'FAIL'}] {label}: true beta={beta_true}, "
              f"recovered mean={mean_beta:.3f} (sd={sd_beta:.3f}) over {N_REPS} reps, "
              f"mean fit R2={mean_r2:.4f} ({'expected high' if expect_high_r2 else 'expected LOW -- flat spectrum, no real slope to explain'})")
        results.append(dict(check=f"8a recovery, {label}", beta_true=beta_true,
                             beta_recovered_mean=mean_beta, beta_recovered_sd=sd_beta,
                             fit_R2_mean=mean_r2, n_reps=N_REPS, passed=bool(passed)))

    out = pd.DataFrame(results)
    out.to_csv(OUT / "task8_spectral_slope_validation.csv", index=False)
    print("\nWrote", OUT / "task8_spectral_slope_validation.csv")
    all_pass = out["passed"].all()
    print(f"\n8a overall: {'ALL PASS -- implementation confirmed correct' if all_pass else 'FAILURE DETECTED -- see above'}")

    if not all_pass:
        print("Stopping before 8b: per audit rules, do not proceed to explain a failure as 'real data property'")
        return

    # ============================================================
    # 8b. Diagnostic figure: binned periodogram, 3 representative real sites
    # ============================================================
    print("\n=== 8b. Diagnostic periodogram figure (3 representative sites) ===")
    resid = pd.read_csv(PROC / "harmonic_residuals.csv", parse_dates=["date"])
    sub = resid[(resid["product"] == "OISST_v2.1") & (resid["extraction"] == "single_pixel")]

    sites_chosen = ["Central_GBR", "Palau", "N_Red_Sea_Aqaba"]  # GBR (mid-amplitude reef), Palau (lowest-amplitude/weakest signal site), Aqaba (corrected pixel)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=False)

    for ax, site, color in zip(axes, sites_chosen, OKABE_ITO):
        r = sub[sub.site == site].sort_values("date")
        resid_vals = r["resid"].to_numpy()
        resid_vals = resid_vals[np.isfinite(resid_vals)]
        n = len(resid_vals)
        r0 = resid_vals - resid_vals.mean()
        freqs = np.fft.rfftfreq(n, d=1.0)
        power = np.abs(np.fft.rfft(r0)) ** 2
        f_lo, f_hi = 1.0 / 730, 1.0 / 10
        mask = (freqs >= f_lo) & (freqs <= f_hi) & (freqs > 0) & (power > 0)
        f_band, p_band = freqs[mask], power[mask]
        log_edges = np.linspace(np.log10(f_lo), np.log10(f_hi), 21)
        bin_idx = np.clip(np.digitize(np.log10(f_band), log_edges) - 1, 0, 19)
        xb, yb = [], []
        for b in range(20):
            in_bin = bin_idx == b
            if in_bin.sum() >= 1:
                xb.append(np.mean(np.log10(f_band[in_bin])))
                yb.append(np.log10(np.mean(p_band[in_bin])))
        period_days = 1.0 / (10 ** np.array(xb))
        ax.plot(period_days, yb, "o-", color=color, ms=4, lw=1.2)
        ax.set_xscale("log")
        ax.invert_xaxis()
        ax.set_xlabel("period (days)")
        ax.set_title(site)
        ax.axvline(100, color="grey", lw=0.7, ls="--", alpha=0.6)
        beta_hat, r2, _ = spectral_slope(resid_vals, dt_days=1.0, period_band_days=(10, 730))
        ax.text(0.03, 0.05, f"fit beta={beta_hat:.2f}\nfit R2={r2:.2f}", transform=ax.transAxes,
                fontsize=8, va="bottom")

    axes[0].set_ylabel("log10(binned power)")
    fig.suptitle("Binned periodogram, 2-harmonic residuals, full record (10d-2yr band; dashed line = 100-day period)")
    fig.tight_layout()
    fig_path = FIGOUT / "task8_periodogram_diagnostic.png"
    fig.savefig(fig_path, dpi=200)
    print("Wrote", fig_path)


if __name__ == "__main__":
    main()
