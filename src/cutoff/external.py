"""External (magnetospheric) field for phase 2c: Tsyganenko T89c added to the internal IGRF field.

Frames (docs/NOTES.md, "Fase 2c"):
- GEO: geocentric Cartesian, Earth-fixed (the frame of ``cutoff.field``), positions in units of a = 6371.2 km.
- GSM: X from the Earth towards the Sun; the centred-dipole north axis d̂ lies in the X–Z plane with d̂·Ẑ > 0;
  Ŷ = Ẑ × X̂. Dipole tilt ψ = asin(d̂·X̂), positive when the northern geomagnetic pole leans towards the Sun.
- d̂ = −m̂, with m̂ the dipole-moment unit vector of our IGRF evaluator (``IGRFField.dipole()``, IGRF-14 at the
  field's epoch). The Sun direction comes from ERFA (pyerfa): heliocentric Earth position (``epv00``) rotated
  from GCRS to the terrestrial frame with ``c2t06a`` (polar motion 0, UT1 = UTC; errors of < 1 s of time and
  < 1″ are irrelevant for a field model of this accuracy). Light-time and aberration (~20″) are neglected.

T89c: ``geopack.t89.t89(iopt, ps, x, y, z)`` (geopack 1.0.13, Python port by S. Tian of Tsyganenko's T89c,
release of 1996-02-12; positions in Re = 6371.2 km, the same length as a; field in nT, GSM). Only the module
``geopack.t89`` is imported: ``geopack.geopack`` downloads IGRF files from the internet when imported.
iopt = 1…7 ↔ Kp = 0,0+ | 1−,1,1+ | … | 5−,5,5+ | ≥ 6− (T89c docstring).
"""
from __future__ import annotations

import datetime as dt
import math

import erfa
import numpy as np
from geopack.t89 import t89 as _t89

MAX_EPOCH_GAP_YEARS = 1.0     # |UTC − internal-field epoch| allowed (dipole axis moves ~0.1°/yr; review 2026-12-03)


def _as_naive_utc(t: dt.datetime) -> dt.datetime:
    """Naive datetimes are taken as UTC; aware ones must have a zero UTC offset (no silent conversion)."""
    if t.tzinfo is not None:
        if t.utcoffset() != dt.timedelta(0):
            raise ValueError(f"time {t.isoformat()} is not UTC; give UTC times")
        t = t.replace(tzinfo=None)
    return t


def _tt_ut1(t_utc: dt.datetime):
    t_utc = _as_naive_utc(t_utc)
    sec = t_utc.second + t_utc.microsecond * 1e-6
    u1, u2 = erfa.dtf2d("UTC", t_utc.year, t_utc.month, t_utc.day, t_utc.hour, t_utc.minute, sec)
    a1, a2 = erfa.utctai(u1, u2)
    tt1, tt2 = erfa.taitt(a1, a2)
    return (tt1, tt2), (u1, u2)          # UT1 ≈ UTC


def sun_unit_geo(t_utc: dt.datetime) -> np.ndarray:
    """Unit vector from the Earth's centre to the Sun in GEO (Earth-fixed) Cartesian coordinates."""
    (tt1, tt2), (u1, u2) = _tt_ut1(t_utc)
    pvh, _ = erfa.epv00(tt1, tt2)
    s_gcrs = -np.asarray(pvh["p"], dtype=float)          # Earth→Sun = −(heliocentric Earth position)
    rc2t = erfa.c2t06a(tt1, tt2, u1, u2, 0.0, 0.0)
    s = rc2t @ s_gcrs
    return s / np.linalg.norm(s)


def gsm_matrix(t_utc: dt.datetime, m_unit_geo) -> tuple[np.ndarray, float]:
    """(A, ψ_rad): rows of A are the GSM axes in GEO, so v_GSM = A @ v_GEO; ψ is the dipole tilt."""
    x_hat = sun_unit_geo(t_utc)
    d = -np.asarray(m_unit_geo, dtype=float)
    d = d / np.linalg.norm(d)
    z = d - np.dot(d, x_hat) * x_hat
    z_hat = z / np.linalg.norm(z)
    y_hat = np.cross(z_hat, x_hat)
    psi_rad = math.asin(float(np.clip(np.dot(d, x_hat), -1.0, 1.0)))
    return np.vstack((x_hat, y_hat, z_hat)), psi_rad


def kp_to_iopt(kp: float) -> int:
    """T89c disturbance level for a Kp value (bins of the T89c docstring; Kp ≥ 6− → 7)."""
    if not (0.0 <= kp <= 9.0):
        raise ValueError(f"Kp must be in [0, 9], got {kp}")
    thirds = round(kp * 3.0)
    if abs(kp * 3.0 - thirds) > 0.05:
        raise ValueError(f"Kp must be a multiple of 1/3 (0, 0+, 1-, 1, ...), got {kp}")
    # Kp in thirds: 0 → 0, 0+ → 1;  1− → 2, 1 → 3, 1+ → 4; ...
    if thirds <= 1:
        return 1
    return min(7, (thirds + 1) // 3 + 1)


class T89Field:
    """Internal field + T89c at a fixed UTC time and disturbance level ``iopt`` (1…7). Interface ``B_T(x_a)``."""

    def __init__(self, internal, iopt: int, t_utc: dt.datetime):
        if int(iopt) != iopt or not (1 <= iopt <= 7):
            raise ValueError(f"iopt must be an integer in 1..7, got {iopt}")
        t_utc = _as_naive_utc(t_utc)
        t_dec = t_utc.year + (t_utc - dt.datetime(t_utc.year, 1, 1)).total_seconds() / (365.25 * 86400.0)
        if abs(t_dec - internal.epoch_year) > MAX_EPOCH_GAP_YEARS:
            raise ValueError(f"UTC {t_utc.isoformat()} is {t_dec - internal.epoch_year:+.2f} yr from the internal "
                             f"field epoch {internal.epoch_year}; the GSM frame uses that epoch's dipole")
        self.internal = internal
        self.iopt = int(iopt)
        self.t_utc = t_utc
        self.A, self.psi_rad = gsm_matrix(t_utc, internal.dipole().m_unit)

    def B_ext_T(self, x_a) -> np.ndarray:
        xg = self.A @ np.asarray(x_a, dtype=float)
        bx, by, bz = _t89(self.iopt, self.psi_rad, float(xg[0]), float(xg[1]), float(xg[2]))
        return (self.A.T @ np.array([bx, by, bz], dtype=float)) * 1e-9

    def B_T(self, x_a) -> np.ndarray:
        return self.internal.B_T(x_a) + self.B_ext_T(x_a)
