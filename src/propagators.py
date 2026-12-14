import math
from datetime import datetime
import numpy as np
from sgp4.api import Satrec, jday
from .constants import MU_EARTH, R_EARTH, J2_EARTH


def propagate_tle_teme(line1: str, line2: str, epochs: list[datetime]) -> tuple[np.ndarray, np.ndarray]:
    """Propagates a TLE object in TEME using SGP4 across a list of UTC datetimes."""
    sat = Satrec.twoline2rv(line1, line2)
    n = len(epochs)
    jd_arr = np.empty(n, dtype=float)
    fr_arr = np.empty(n, dtype=float)

    for i, dt in enumerate(epochs):
        jd_arr[i], fr_arr[i] = jday(
            dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second + dt.microsecond * 1e-6
        )

    err, r_obj, _ = sat.sgp4_array(jd_arr, fr_arr)
    if np.any(err != 0):
        raise RuntimeError(f"SGP4 propagation returned error codes: {np.unique(err)}")

    return r_obj, jd_arr + fr_arr


def propagate_space_tracker_teme(
    t_sec: np.ndarray,
    sma_km: float = 6878.0,
    inc_deg: float = 97.4,
    ecc: float = 0.0,
    raan_deg: float = 72.628,
    argp_deg: float = 331.7425,
    m0_deg: float = 0.0,
    use_j2: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagates circular space-based tracker in TEME with optional J2 secular drift."""
    inc = math.radians(inc_deg)
    raan0 = math.radians(raan_deg)
    argp0 = math.radians(argp_deg)
    m0 = math.radians(m0_deg)

    n = math.sqrt(MU_EARTH / (sma_km ** 3))
    if use_j2:
        p = sma_km * (1.0 - ecc ** 2)
        k = 1.5 * n * J2_EARTH * ((R_EARTH / p) ** 2)
        raan_dot = -k * math.cos(inc)
        argp_dot = 0.5 * k * (5.0 * math.cos(inc) ** 2 - 1.0)
        m_dot = n + 0.5 * k * math.sqrt(1.0 - ecc ** 2) * (3.0 * math.cos(inc) ** 2 - 1.0)
    else:
        raan_dot = argp_dot = 0.0
        m_dot = n

    raan = raan0 + raan_dot * t_sec
    u = (argp0 + argp_dot * t_sec) + (m0 + m_dot * t_sec)

    co, so = np.cos(raan), np.sin(raan)
    cu, su = np.cos(u), np.sin(u)
    ci, si = math.cos(inc), math.sin(inc)

    r_teme = sma_km * np.column_stack([
        co * cu - so * su * ci,
        so * cu + co * su * ci,
        su * si,
    ])
    v_mag = math.sqrt(MU_EARTH / sma_km)
    v_teme = v_mag * np.column_stack([
        -co * su - so * cu * ci,
        -so * su + co * cu * ci,
        cu * si,
    ])
    return r_teme, v_teme
