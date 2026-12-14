"""Muon bending in the geomagnetic field inside the atmosphere (T18): first-order estimate of how much it moves the
N–S and E–W asymmetries. Decision and limits: docs/NOTES.md 2026-12-09 (pre-approved by JMN, "te preapruebo el resto").

- Bending: du/ds = (k q / p) u × B for the source direction u (unit vector towards where the muon comes from), with
  k = c/1e9 GeV/(T m) and B constant along the path (the site's IGRF field). The zenith changes at the rate
  (k q / p) (u × B)·∂u/∂Z. Sign: Lipari2000 p. 6, eq. (6) (positive particles moving east are bent up).
- Momentum along the path: total energy grows backwards from the ground with the muon stopping power dE/dX (a callable,
  GeV cm²/g; MCEq's own table in the script) over the slant depth of a flat atmosphere (Z ≤ 60°).
- A muon detected at zenith Z with deflection δ was produced at Z − δ; the straight-path approximation takes the
  detected intensity as Σ_q f_q I(Z − δ_q, A). This is an upper estimate for the transport part of the zenith
  dependence (decay, energy loss) as long as that part makes I fall with Z; along the curved path it feels only c·δ (c_decay = 1/2;
  scripts/bending_path_weights.py; docs/NOTES.md 2026-12-09, afternoon). Production altitude is a parameter
  (NEEDS_REFERENCE for its distribution): it is scanned.
- asymmetry_shift evaluates the map at Z − δ: do not use it with a piecewise map (DirectionMap) at a node, where each
  charge takes a different segment slope (audit 2026-12-09, R1-C1). scripts/muon_bending_estimate.py uses the linear
  estimator (linear_shift_pct) instead.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.constants as sc
from scipy.integrate import solve_ivp

K_GEV_PER_T_M = sc.c / 1e9          # 1/r [1/m] = K B[T] / p[GeV/c]
MUON_MASS_GEV = sc.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3   # CODATA (scipy)
ARMS = {"NS": (180.0, 0.0), "EW": (270.0, 90.0)}   # (X, Y) of A = (I_X - I_Y)/(I_X + I_Y); azimuth the muon comes from


def source_unit(zenith_deg, azimuth_deg):
    """Unit vector (east, north, up) towards the direction a muon arrives from (azimuth from north, clockwise)."""
    z, a = math.radians(zenith_deg), math.radians(azimuth_deg)
    return np.array([math.sin(z) * math.sin(a), math.sin(z) * math.cos(a), math.cos(z)])


def zenith_rate_factor(zenith_deg, azimuth_deg, B_enu):
    """(u × B)·∂u/∂Z: dZ/ds = (K q / p) × this, for B in (east, north, up), any unit."""
    z, a = math.radians(zenith_deg), math.radians(azimuth_deg)
    du_dZ = np.array([math.cos(z) * math.sin(a), math.cos(z) * math.cos(a), -math.sin(z)])
    return float(np.dot(np.cross(source_unit(zenith_deg, azimuth_deg), np.asarray(B_enu, float)), du_dZ))


def path_integral_m_per_GeV(p_ground_GeVc, zenith_deg, h_prod_m, h_site_m, Xv_of_h, dEdX, mass_GeV=MUON_MASS_GEV,
                            n=4000):
    """∫ ds / p(s) (m per GeV/c) from the ground to the production altitude along zenith Z (flat atmosphere).

    Xv_of_h(h_m): vertical depth above altitude h (g/cm²); dEdX(E_GeV): stopping power magnitude (GeV cm²/g)."""
    c = math.cos(math.radians(zenith_deg))
    h = np.linspace(h_site_m, h_prod_m, n)
    X = (Xv_of_h(h_site_m) - np.asarray([Xv_of_h(v) for v in h], float)) / c      # slant depth below each point
    E0 = math.sqrt(p_ground_GeVc ** 2 + mass_GeV ** 2)
    sol = solve_ivp(lambda x, E: [dEdX(E[0])], (0.0, X[-1]), [E0], t_eval=X, rtol=1e-9, atol=1e-12)
    p = np.sqrt(np.maximum(sol.y[0] ** 2 - mass_GeV ** 2, 0.0))
    s = (h - h_site_m) / c
    return float(np.trapezoid(1.0 / p, s))


def asymmetry_shift(I, zenith_deg, pair, charges, B_enu):
    """A(with bending) − A(without). I(Z_deg, A_deg): intensity map; charges {q: (fraction, d_q)} with
    d_q = K × <∫ds/p>_q (rad per unit of B); deflection δ_q(A) = q d_q (u × B)·∂u/∂Z."""
    out = []
    for bend in (False, True):
        val = []
        for A in ARMS[pair]:
            g = zenith_rate_factor(zenith_deg, A, B_enu)
            val.append(sum(f * I(zenith_deg - (math.degrees(q * d * g) if bend else 0.0), A)
                           for q, (f, d) in charges.items()))
        out.append((val[0] - val[1]) / (val[0] + val[1]))
    return out[1] - out[0]


def weighted_mean(p, w, J, p_min, n=2000):
    """∫ w J dp / ∫ w dp over p ≥ p_min. w and J (positive) are interpolated in log-log on a fine grid that starts exactly
    at p_min, as flux.mceq_flux.integral_flux does for the intensity map: p_min need not be a grid node, but the grid must
    reach below it (audit 2026-12-13, R1-G1/R1-C1: selecting nodes dropped the muons between p_min and the next node)."""
    p, w, J = (np.asarray(v, float) for v in (p, w, J))
    if not p[0] <= p_min < p[-1]:
        raise ValueError(f"p_min {p_min} outside the grid [{p[0]:.4g}, {p[-1]:.4g})")
    if np.any(w <= 0) or np.any(J <= 0):
        raise ValueError("w and J must be positive (log-log interpolation)")
    x = np.geomspace(p_min, p[-1], n)
    wx, Jx = (np.exp(np.interp(np.log(x), np.log(p), np.log(v))) for v in (w, J))
    return float(np.trapezoid(wx * Jx, x) / np.trapezoid(wx, x))
