"""Angular integration of directional intensities (docs/NOTES.md, "Flujo integrado en ángulo").

J(Z_max) = ∫_0^{2π} dφ ∫_0^{Z_max} I(θ, φ) cos θ sin θ dθ   [m^-2 s^-1 if I is in m^-2 s^-1 sr^-1]
i.e. the flux through a horizontal surface from directions with zenith ≤ Z_max (the last zenith of the grid).
Azimuth: the samples are equally spaced over 360°, so the periodic trapezoid is the mean times 2π.
Zenith: trapezoid in θ (radians) of the azimuth-mean times cos θ sin θ.
"""
from __future__ import annotations

import numpy as np


def horizontal_flux(zenith_deg, intensity) -> float:
    """``zenith_deg``: increasing zenith samples (deg), first one normally 0. ``intensity``: array (n_zenith, n_azimuth)
    at equally spaced azimuths over 360°. Returns J over [zenith_deg[0], zenith_deg[-1]]."""
    z = np.asarray(zenith_deg, dtype=float)
    I = np.asarray(intensity, dtype=float)
    if I.ndim != 2 or I.shape[0] != z.size:
        raise ValueError("intensity must have shape (len(zenith_deg), n_azimuth)")
    if np.any(np.diff(z) <= 0):
        raise ValueError("zenith_deg must be strictly increasing")
    th = np.radians(z)
    f = I.mean(axis=1) * np.cos(th) * np.sin(th)
    return float(2.0 * np.pi * np.trapezoid(f, th))
