"""Störmer cutoff rigidity in a centred dipole.

Equation (Cooke1985, p. 330):
    R_S = M cos^4(lambda) / { r^2 [1 + (1 - cos^3(lambda) cos(A) sin(Z))^(1/2)]^2 }   [GV]
with lambda the magnetic latitude, r the distance from the dipole in units of the reference radius,
A the azimuth measured clockwise from geomagnetic east (positive particles), Z the zenith angle.
Vertical (Z = 0): R_S = (M/4) cos^4(lambda) / r^2.

Dipole moment in rigidity units: M = c * B0 * a with B0 = sqrt(g10^2 + g11^2 + h11^2) (docs/NOTES.md, 2026-11-29).
"""
from __future__ import annotations

import numpy as np

from .constants import A_REF_M, C_M_S
from .coords import geodetic_to_cartesian_a, geodetic_up_unit


def stormer_cutoff_GV(lat_m_deg, r_a, M_GV, zenith_deg=0.0, azimuth_deg=0.0):
    """Störmer cutoff (GV) for direction (Z, A); A clockwise from geomagnetic east (Cooke1985 p. 330)."""
    lam = np.radians(lat_m_deg)
    Z = np.radians(zenith_deg)
    A = np.radians(azimuth_deg)
    cl = np.cos(lam)
    denom = np.asarray(r_a, dtype=float) ** 2 * (1.0 + np.sqrt(1.0 - cl**3 * np.cos(A) * np.sin(Z))) ** 2
    return M_GV * cl**4 / denom


def stormer_vertical_GV(lat_m_deg, r_a, M_GV):
    """Vertical Störmer cutoff (GV): (M/4) cos^4(lambda) / r^2."""
    return M_GV / 4.0 * np.cos(np.radians(lat_m_deg)) ** 4 / np.asarray(r_a, dtype=float) ** 2


def _B0_nT(g10_nT, g11_nT, h11_nT) -> float:
    return float(np.sqrt(g10_nT**2 + g11_nT**2 + h11_nT**2))


def dipole_M_GV(g10_nT, g11_nT, h11_nT) -> float:
    """Dipole moment in GV: c [m/s] * B0 [T] * a [m] / 1e9."""
    B0_T = _B0_nT(g10_nT, g11_nT, h11_nT) * 1e-9
    return C_M_S * B0_T * A_REF_M / 1e9


def dipole_axis_unit(g10_nT, g11_nT, h11_nT) -> np.ndarray:
    """Unit vector of the dipole moment in geocentric Cartesian coordinates: (g11, h11, g10)/B0.

    With g10 < 0 (present field) it points towards the geographic south hemisphere.
    """
    return np.array([g11_nT, h11_nT, g10_nT], dtype=float) / _B0_nT(g10_nT, g11_nT, h11_nT)


def geomagnetic_latitude_deg(x_unit, m_unit) -> float:
    """Centred-dipole magnetic latitude = asin(-x̂·m̂); positive in the geomagnetic northern hemisphere."""
    x = np.asarray(x_unit, dtype=float)
    x = x / np.linalg.norm(x)
    return float(np.degrees(np.arcsin(np.clip(-np.dot(x, m_unit), -1.0, 1.0))))


def stormer_at_direction_GV(g10_g11_h11_nT, lat_deg, lon_deg, alt_km, zenith_deg, azimuth_deg) -> float:
    """Störmer cutoff (GV) of the centred dipole at a geodetic point, for an arrival direction (zenith, azimuth
    clockwise from GEOGRAPHIC north, where the particle comes from). Azimuth in the formula: A = Az − 90° − δ, with δ the
    geographic azimuth of geomagnetic north (A is clockwise from geomagnetic east, Cooke1985 p. 330)."""
    m = dipole_axis_unit(*g10_g11_h11_nT)
    x = geodetic_to_cartesian_a(lat_deg, lon_deg, alt_km)
    lam = np.radians(lon_deg)
    east = np.array([-np.sin(lam), np.cos(lam), 0.0])
    north = np.cross(geodetic_up_unit(lat_deg, lon_deg), east)
    delta_deg = np.degrees(np.arctan2(np.dot(-m, east), np.dot(-m, north)))
    return float(stormer_cutoff_GV(geomagnetic_latitude_deg(x, m), float(np.linalg.norm(x)),
                                   dipole_M_GV(*g10_g11_h11_nT), zenith_deg, azimuth_deg - 90.0 - delta_deg))
