"""
Photoperiod from latitude and day-of-year via the Forsythe et al. (1995)
CBM model.

Forsythe, W.C., Rykiel, E.J., Stahl, R.S., Wu, H., Schoolfield, R.M. (1995)
"A model comparison for daylength as a function of latitude and day of
year." Ecological Modelling 80: 87-95.

Daylength coefficient p = 0.8333 (sunrise/sunset defined at the standard
solar elevation angle used by Forsythe et al. for civil daylength,
corresponding to the sun's centre 0.8333 deg below the horizon, i.e.
accounting for refraction and the solar disc radius) -- this is the value
explicitly recommended in Forsythe et al. (1995) for general daylength
calculations and is what is used here.
"""
import numpy as np

P_COEFFICIENT = 0.8333


def daylength_hours(doy: np.ndarray, lat_deg: float, p: float = P_COEFFICIENT) -> np.ndarray:
    doy = np.asarray(doy, dtype=float)
    lat = np.radians(lat_deg)

    theta = 0.2163108 + 2 * np.arctan(0.9671396 * np.tan(0.00860 * (doy - 186)))
    phi = np.arcsin(0.39795 * np.cos(theta))

    num = np.sin(np.radians(p) ) + np.sin(lat) * np.sin(phi)
    den = np.cos(lat) * np.cos(phi)
    ratio = np.clip(num / den, -1, 1)
    D = 24 - (24 / np.pi) * np.arccos(ratio)
    return D
