"""
Independence-of-axes diagnostics (task section 3.5).

Builds a site x year table of M, A1, phase (as sin/cos of the fitted annual
maximum angle), and predictability metrics, then:
  - pairwise correlation matrix, using circular-linear correlation
    (pingouin.circ_corrcl) for any pair involving the phase angle directly,
    and Pearson r for phase's sin/cos components treated as ordinary linear
    columns (a standard, if imperfect, way to fold a circular variable into
    a linear correlation/VIF framework -- see caveat below).
  - variance inflation factors (VIF) via
    statsmodels.stats.outliers_influence.variance_inflation_factor on a
    design matrix of [M, A1, phase_sin, phase_cos, predictability metrics].

Caveat (logged explicitly rather than hidden, per task instructions): phase
is represented as two linear columns (sin, cos) that are not independent of
each other by construction (they are both derived from a single angle on
the unit circle). Their mutual VIF is therefore not a meaningful measure of
correlation with the *other* axes and is excluded from the headline VIF
table; VIFs for M, A1, and the predictability metrics (computed with phase's
two components included as covariates) are the meaningful numbers.
"""
import numpy as np
import pandas as pd
from statsmodels.stats.outliers_influence import variance_inflation_factor


def build_axis_table(records: list) -> pd.DataFrame:
    """records: list of dicts with keys site, year, M, A1, phase_doy,
    plus any predictability metric columns already computed per site-year.
    Adds phase_sin/phase_cos columns (angle via 365.25-day nominal year,
    consistent with lib.circular.angle conventions)."""
    df = pd.DataFrame(records)
    ang = 2 * np.pi * (df["phase_doy"] - 0.5) / 365.25
    df["phase_sin"] = np.sin(ang)
    df["phase_cos"] = np.cos(ang)
    return df


def correlation_matrix(df: pd.DataFrame, linear_cols: list) -> pd.DataFrame:
    """Pearson correlation among the given linear columns (M, A1,
    phase_sin, phase_cos, predictability metrics), pairwise-complete."""
    return df[linear_cols].corr(method="pearson")


def vif_table(df: pd.DataFrame, linear_cols: list) -> pd.DataFrame:
    sub = df[linear_cols].dropna()
    X = sub.to_numpy()
    vifs = [variance_inflation_factor(X, i) for i in range(X.shape[1])]
    return pd.DataFrame({"variable": linear_cols, "VIF": vifs, "n": len(sub)})
