"""
Colwell (1974) predictability P = C (constancy) + M (contingency).

Colwell, C.S. (1974) "Predictability, constancy, and contingency of
periodic phenomena." Ecology 55: 1148-1153.

Method: build an S (states) x T (time-of-year classes) frequency matrix
from monthly-aggregated SST discretised into fixed-width bins. Then:
  H(X)      = uncertainty with respect to state alone
  H(Y)      = uncertainty with respect to time (=log2(T) exactly, since each
              of the T columns has the same total count when the series
              covers whole years)
  H(XY)     = joint uncertainty
  H(X|Y)    = H(XY) - H(Y)
  C = 1 - H(X|Y)/log2(S)      (constancy)
  M = (H(X) + H(Y) - H(XY))/log2(S)   (contingency, i.e. mutual information
        normalised by log2(S))
  P = C + M
All logs base 2, matching the original Colwell formulation. State count S
depends on the bin width AND each series' realised temperature range, so P
values are only safely compared across bin widths / sites after checking
S is reported alongside P (see task decisions.md: this is a spec limitation
being surfaced, not hidden).
"""
import numpy as np
import pandas as pd


def _entropy(p):
    p = p[p > 0]
    return -np.sum(p * np.log2(p))


def colwell_PCM(monthly_values: np.ndarray, months: np.ndarray, bin_width: float,
                 bin_min: float = None, bin_max: float = None):
    """
    monthly_values: 1-D array of monthly-mean SST (or anomaly if detrended
        series requested by caller), one value per site-month.
    months: 1-D array of calendar month (1-12) matching monthly_values.
    bin_width: state bin width in degC.
    Returns dict with P, C, M, S (n states used), T (=12), n_months.
    """
    monthly_values = np.asarray(monthly_values, dtype=float)
    months = np.asarray(months, dtype=int)
    mask = np.isfinite(monthly_values)
    monthly_values = monthly_values[mask]
    months = months[mask]

    if bin_min is None:
        bin_min = np.floor(monthly_values.min() / bin_width) * bin_width
    if bin_max is None:
        bin_max = np.ceil(monthly_values.max() / bin_width) * bin_width
    edges = np.arange(bin_min, bin_max + bin_width, bin_width)
    if len(edges) < 2:
        edges = np.array([bin_min, bin_min + bin_width])
    state_idx = np.clip(np.digitize(monthly_values, edges) - 1, 0, len(edges) - 2)
    S = len(edges) - 1
    T = 12

    mat = np.zeros((S, T))
    for s, mo in zip(state_idx, months):
        mat[s, mo - 1] += 1
    N = mat.sum()
    if N == 0:
        return dict(P=np.nan, C=np.nan, M=np.nan, S=S, T=T, n_months=0)

    p_xy = mat / N
    p_x = p_xy.sum(axis=1)
    p_y = p_xy.sum(axis=0)

    HX = _entropy(p_x)
    HY = _entropy(p_y)
    HXY = _entropy(p_xy.flatten())
    HXgY = HXY - HY

    log2S = np.log2(S) if S > 1 else np.nan
    # Colwell (1974): P = 1 - H(X|Y)/log2(S); C = 1 - H(X)/log2(S);
    # M = P - C = (H(X) + H(Y) - H(XY))/log2(S). (An earlier version of this
    # function incorrectly set C to the formula for P, which double-counted
    # M and let P exceed 1 -- caught by a synthetic perfectly-predictable
    # sanity check, where P must equal exactly 1.)
    P = 1 - HXgY / log2S if log2S and log2S > 0 else np.nan
    C = 1 - HX / log2S if log2S and log2S > 0 else np.nan
    M = P - C if log2S and log2S > 0 else np.nan
    return dict(P=P, C=C, M=M, S=S, T=T, n_months=int(N))


def monthly_means(daily_dates: pd.DatetimeIndex, daily_values: np.ndarray):
    df = pd.DataFrame({"value": daily_values}, index=daily_dates)
    m = df.resample("MS").mean()
    return m.index.year.to_numpy(), m.index.month.to_numpy(), m["value"].to_numpy()
