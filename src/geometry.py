import math
import numpy as np
from .constants import R_EARTH, FLATTENING, AU_KM


def gmst_rad(jd_ut1: float) -> float:
    """Greenwich Mean Sidereal Time (rad) from Julian Date."""
    t_ut1 = (jd_ut1 - 2451545.0) / 36525.0
    gmst_sec = (
        67310.54841
        + (876600.0 * 3600.0 + 8640184.812866) * t_ut1
        + 0.093104 * (t_ut1 ** 2)
        - 6.2e-6 * (t_ut1 ** 3)
    )
    return (gmst_sec * (math.pi / 180.0) / 240.0) % (2.0 * math.pi)


def sun_position_teme(jd_array: np.ndarray) -> np.ndarray:
    """Analytical solar position vector in TEME/ECI (km)."""
    t_ut1 = (jd_array - 2451545.0) / 36525.0
    lambda_m = (280.460 + 36000.771 * t_ut1) % 360.0
    m_sun = np.radians((357.5291092 + 35999.05034 * t_ut1) % 360.0)
    lambda_ecl = np.radians(
        lambda_m + 1.914666471 * np.sin(m_sun) + 0.019994643 * np.sin(2.0 * m_sun)
    )
    eps = math.radians(23.439291) - np.radians(0.0130042) * t_ut1
    r_mag = (
        1.000140612
        - 0.016708617 * np.cos(m_sun)
        - 0.000139589 * np.cos(2.0 * m_sun)
    ) * AU_KM

    return np.column_stack([
        r_mag * np.cos(lambda_ecl),
        r_mag * np.cos(eps) * np.sin(lambda_ecl),
        r_mag * np.sin(eps) * np.sin(lambda_ecl),
    ])


def is_sunlit_cylindrical(r_sat: np.ndarray, r_sun: np.ndarray) -> np.ndarray:
    """Cylindrical Earth-shadow check (True = object is illuminated by the Sun)."""
    s_hat = r_sun / np.linalg.norm(r_sun, axis=1, keepdims=True)
    proj = np.einsum("ij,ij->i", r_sat, s_hat)
    perp_sq = np.einsum("ij,ij->i", r_sat, r_sat) - proj ** 2
    return (proj > 0.0) | (perp_sq > R_EARTH ** 2)


def geodetic_to_ecef(lat_deg: float, lon_deg: float, alt_m: float) -> tuple[np.ndarray, np.ndarray]:
    """Converts WGS-84 geodetic coordinates to ECEF position (km) and ECEF->SEZ matrix."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    alt_km = alt_m / 1000.0
    e2 = 2.0 * FLATTENING - FLATTENING ** 2
    n_prime = R_EARTH / math.sqrt(1.0 - e2 * (math.sin(lat) ** 2))

    r_site = np.array([
        (n_prime + alt_km) * math.cos(lat) * math.cos(lon),
        (n_prime + alt_km) * math.cos(lat) * math.sin(lon),
        (n_prime * (1.0 - e2) + alt_km) * math.sin(lat),
    ])

    slat, clat = math.sin(lat), math.cos(lat)
    slon, clon = math.sin(lon), math.cos(lon)
    r_ecef_to_sez = np.array([
        [slat * clon, slat * slon, -clat],
        [-slon,       clon,        0.0],
        [clat * clon, clat * slon,  slat],
    ])
    return r_site, r_ecef_to_sez


def teme_to_ecef(r_teme: np.ndarray, theta_gmst: np.ndarray) -> np.ndarray:
    """Rotates TEME position vectors to ECEF using Greenwich Mean Sidereal Time."""
    cth, sth = np.cos(theta_gmst), np.sin(theta_gmst)
    return np.column_stack([
        cth * r_teme[:, 0] + sth * r_teme[:, 1],
        -sth * r_teme[:, 0] + cth * r_teme[:, 1],
        r_teme[:, 2],
    ])
