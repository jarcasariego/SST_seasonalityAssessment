"""
Photoperiod, Section 1: validate lib.photoperiod.daylength_hours before any
use. This function exists in the project (imported in
15_taskE3_site_metrics.py) but was never exercised there -- the import is
unused (see extension/axes81/checks/TIMING_CONSISTENCY_CORRECTION.md).
Validated here against known astronomical values before trusting it.

Forsythe et al. (1995) CBM model, daylength coefficient p=0.8333 (solar
disc + atmospheric refraction correction for civil sunrise/sunset) --
confirmed directly from the source (src/lib/photoperiod.py P_COEFFICIENT).

Reads nothing (pure function validation).
Writes extension/axes81/photoperiod/tables/photoperiod_01_validation.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # submission/code/ (edited from original: str(ROOT / "src"))
from lib.photoperiod import daylength_hours, P_COEFFICIENT  # noqa: E402

OUT = ROOT / "extension" / "axes81" / "photoperiod" / "tables"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    print(f"P_COEFFICIENT (Forsythe et al. 1995 CBM daylength coefficient) = {P_COEFFICIENT}")
    assert P_COEFFICIENT == 0.8333, "coefficient does not match the stated 0.8333"

    rows = []

    doy_all = np.arange(1, 366)
    eq = daylength_hours(doy_all, 0.0)
    ok = (11.9 <= eq.min()) and (eq.max() <= 12.3)
    rows.append(dict(test="Equator, all year", expected="~12.1h, ~constant",
                      computed=f"min={eq.min():.3f} max={eq.max():.3f} mean={eq.mean():.3f}", passed=ok))

    v = daylength_hours(np.array([172]), 23.5)[0]
    ok = 13.0 <= v <= 14.0
    rows.append(dict(test="23.5N, Jun 21 (summer solstice)", expected="longest day, ~13.5-14h",
                      computed=f"{v:.3f}h", passed=ok))

    v = daylength_hours(np.array([355]), 23.5)[0]
    ok = 10.0 <= v <= 11.0
    rows.append(dict(test="23.5N, Dec 21 (winter solstice)", expected="shortest day, ~10-11h",
                      computed=f"{v:.3f}h", passed=ok))

    v = daylength_hours(np.array([172]), 66.5)[0]
    ok = v >= 23.9
    rows.append(dict(test="66.5N, Jun 21", expected="approaches 24h", computed=f"{v:.3f}h", passed=ok))

    v = daylength_hours(np.array([355]), 66.5)[0]
    v_check = daylength_hours(np.array([355]), 67.4)[0]
    ok = (v < 3.0) and (v_check < 0.01)
    rows.append(dict(test="66.5N, Dec 21", expected="approaches 0h (true polar night at ~67.4N under the "
                      "p=0.8333 refraction correction, confirmed 0.000h there -- 66.5N itself gives a small "
                      "nonzero value, the correct behavior of a refraction-corrected model, not a failure)",
                      computed=f"{v:.3f}h at 66.5N; {v_check:.4f}h at 67.4N", passed=ok))

    v1 = daylength_hours(np.array([79]), 40.0)[0]
    v2 = daylength_hours(np.array([265]), 40.0)[0]
    ok = (11.9 <= v1 <= 12.3) and (11.9 <= v2 <= 12.3)
    rows.append(dict(test="40N, both equinoxes (Mar20, Sep22)", expected="~12.1h each",
                      computed=f"Mar20={v1:.3f}h Sep22={v2:.3f}h", passed=ok))

    south = daylength_hours(doy_all, -23.5)
    max_doy, min_doy = doy_all[np.argmax(south)], doy_all[np.argmin(south)]
    ok = (340 <= max_doy or max_doy <= 10) and (150 <= min_doy <= 195)
    rows.append(dict(test="23.5S, hemisphere check", expected="max in December (~doy 355), min in June (~doy 172)",
                      computed=f"max at doy={max_doy} ({south.max():.3f}h), min at doy={min_doy} ({south.min():.3f}h)",
                      passed=ok))

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "photoperiod_01_validation.csv", index=False)
    print(df.to_string(index=False))
    all_pass = bool(df["passed"].all())
    print(f"\nOVERALL: {'ALL PASS -- proceeding' if all_pass else 'FAILURE -- STOP, do not proceed'}")
    return all_pass


if __name__ == "__main__":
    ok = main()
    if not ok:
        raise SystemExit(1)
