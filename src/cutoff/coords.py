"""WGS84 geodetic <-> geocentric Cartesian (positions in units of the IGRF reference radius a).

Ellipsoid parameters are taken from ppigrf (``WGS84_a`` in km, ``WGS84_e2``), not copied by hand.
Longitude is east-positive; the x axis points to (lat 0, lon 0), z to the geographic north pole.
"""
from __future__ import annotations

import numpy as np
from ppigrf.ppigrf import WGS84_a, WGS84_e2

from .constants import A_REF_KM

WGS84_A_KM = float(WGS84_a)
WGS84_E2 = float(WGS84_e2)


def _prime_vertical_km(sin_phi):
    return WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_phi**2)


def geodetic_to_cartesian_a(lat_deg, lon_deg, h_km) -> np.ndarray:
    """Geocentric Cartesian position (units of a) of a point at geodetic (lat, lon, h)."""
    phi, lam = np.radians(lat_deg), np.radians(lon_deg)
    sp, cp = np.sin(phi), np.cos(phi)
    N = _prime_vertical_km(sp)
    x_km = np.array([(N + h_km) * cp * np.cos(lam),
                     (N + h_km) * cp * np.sin(lam),
                     (N * (1.0 - WGS84_E2) + h_km) * sp])
    return x_km / A_REF_KM


def geodetic_up_unit(lat_deg, lon_deg) -> np.ndarray:
    """Outward unit normal to the WGS84 ellipsoid: (cos phi cos lambda, cos phi sin lambda, sin phi), phi geodetic."""
    phi, lam = np.radians(lat_deg), np.radians(lon_deg)
    return np.array([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)])


def arrival_direction_unit(lat_deg, lon_deg, zenith_deg, azimuth_deg) -> np.ndarray:
    """Unit vector pointing to where the particle arrives FROM (the back-tracing start direction).

    zenith from the local (geodetic) vertical; azimuth geographic, clockwise from north (90 = from the east).
    u = cos Z up + sin Z (sin Az east + cos Az north), with east/north the local geodetic unit vectors.
    """
    phi, lam = np.radians(lat_deg), np.radians(lon_deg)
    Z, Az = np.radians(zenith_deg), np.radians(azimuth_deg)
    up = geodetic_up_unit(lat_deg, lon_deg)
    east = np.array([-np.sin(lam), np.cos(lam), 0.0])
    north = np.array([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)])
    return np.cos(Z) * up + np.sin(Z) * (np.sin(Az) * east + np.cos(Az) * north)


def geodetic_lat_alt(x_a, tol_rad: float = 1e-15, max_iter: int = 50) -> tuple[float, float]:
    """Geodetic latitude (deg) and altitude (km) of a Cartesian point (units of a).

    Fixed-point iteration phi = atan2(z + e^2 N sin(phi), p), then
    h = p cos(phi) + z sin(phi) - a sqrt(1 - e^2 sin^2(phi)) (valid at all latitudes, including the poles).
    """
    x_km = np.asarray(x_a, dtype=float) * A_REF_KM
    p = float(np.hypot(x_km[0], x_km[1]))
    z = float(x_km[2])
    phi = np.arctan2(z, p * (1.0 - WGS84_E2))
    for _ in range(max_iter):
        N = _prime_vertical_km(np.sin(phi))
        phi_new = np.arctan2(z + WGS84_E2 * N * np.sin(phi), p)
        if abs(phi_new - phi) < tol_rad:
            phi = phi_new
            break
        phi = phi_new
    sp = np.sin(phi)
    h_km = p * np.cos(phi) + z * sp - WGS84_A_KM * np.sqrt(1.0 - WGS84_E2 * sp**2)
    return float(np.degrees(phi)), float(h_km)


def geodetic_altitude_km(x_a) -> float:
    """Altitude (km) above the WGS84 ellipsoid of a Cartesian point (units of a)."""
    return geodetic_lat_alt(x_a)[1]
