"""Tracer tests sensitive to what the vertical axial-dipole validation cannot see (independent review of phase 2a,
2026-12-01): the charge sign / back-tracing pairing (the vertical cutoff of an axial dipole is the same for both
charges by mirror symmetry) and the field/tracer in a non-axial orientation.

Störmer for direction (Z, A), A clockwise from geomagnetic east (Cooke1985 p. 330; ``stormer_cutoff_GV``): for
positive particles the cutoff is highest for arrivals from the east (A = 0) and lowest from the west (A = 180°).
Tolerance of the slow test: the one approved for the phase-2a Störmer comparison, |R_C − R_S|/R_S ≤ 0.01, and the
physical bound R_L ≥ R_S − ΔR; fixed before running (docs/NOTES.md, 2026-12-01).
"""
import math

import numpy as np
import pytest

from cutoff.constants import A_REF_KM
from cutoff.field import DipoleField, IGRFField
from cutoff.scan import cutoffs, scan_rigidity
from cutoff.stormer import dipole_M_GV, stormer_cutoff_GV
from cutoff.tracer import trace

EPOCH = 2027.0
R0_A = 1.0 + 20.0 / A_REF_KM


def _axial():
    g10, g11, h11 = IGRFField(EPOCH).g10_g11_h11_nT
    B0_T = math.sqrt(g10**2 + g11**2 + h11**2) * 1e-9
    return B0_T, dipole_M_GV(g10, g11, h11)


def _start(lat_deg, zenith_deg, azimuth_deg):
    """Start on the meridian lon = 0 of an axial dipole (moment along −z): geomagnetic = geographic frame.
    Arrival direction (Z, A), A clockwise from east seen from above (A = 90° → south)."""
    lam, Z, A = (math.radians(v) for v in (lat_deg, zenith_deg, azimuth_deg))
    up = np.array([math.cos(lam), 0.0, math.sin(lam)])
    east = np.array([0.0, 1.0, 0.0])
    north = np.array([-math.sin(lam), 0.0, math.cos(lam)])
    u0 = math.cos(Z) * up + math.sin(Z) * (math.cos(A) * east - math.sin(A) * north)
    return R0_A * up, u0 / np.linalg.norm(u0)


def test_oblique_east_below_stormer_is_forbidden_and_sign_matters():
    """At the equator, Z = 60°: an arrival from the east at 0.95 × its Störmer cutoff is forbidden (Störmer is a
    strict lower bound). The same rigidity is far above the WEST Störmer cutoff, so a charge-sign error would
    turn it allowed: tracing the same start with the opposite charge (mirror image ≙ arrival from the west)
    must be allowed (fates: "allowed", "forbidden_crash", "forbidden_trapped")."""
    B0_T, M = _axial()
    field = DipoleField(np.array([0.0, 0.0, -1.0]), B0_T)
    x0, u_east = _start(0.0, 60.0, 0.0)
    R_east = float(stormer_cutoff_GV(0.0, R0_A, M, 60.0, 0.0))
    R_west = float(stormer_cutoff_GV(0.0, R0_A, M, 60.0, 180.0))
    R = 0.95 * R_east
    assert R > 2.0 * R_west                      # the test discriminates the two signs
    assert trace(field, x0, u_east, R, earth="sphere").fate != "allowed"
    assert trace(field, x0, u_east, R, charge_sign=+1, earth="sphere").fate == "allowed"


def _random_rotation(seed=7):
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


@pytest.mark.parametrize("R_GV", [6.0, 20.0])
def test_rotated_dipole_gives_the_same_trajectory(R_GV):
    """Rotating the dipole axis, the start point and the direction by the same rotation Q must give the same fate,
    the same path length and the rotated end point (spherical Earth is rotation invariant). Exercises all three
    field components and the tracer away from the axial symmetry. 6 GV crashes, 20 GV escapes (lat 20°, Z 30°)."""
    B0_T, _ = _axial()
    Q = _random_rotation()
    m = np.array([0.0, 0.0, -1.0])
    x0, u0 = _start(20.0, 30.0, 45.0)
    kw = dict(earth="sphere", rtol=1e-10, atol=1e-12)
    a = trace(DipoleField(m, B0_T), x0, u0, R_GV, **kw)
    b = trace(DipoleField(Q @ m, B0_T), Q @ x0, Q @ u0, R_GV, **kw)
    assert a.fate == b.fate
    assert b.s_final_a == pytest.approx(a.s_final_a, rel=1e-6)
    assert np.linalg.norm(b.x_final_a - Q @ a.x_final_a) <= 1e-6 * np.linalg.norm(a.x_final_a)


@pytest.mark.slow
@pytest.mark.parametrize("lat, azimuth", [(0.0, 0.0), (0.0, 180.0), (20.0, 0.0), (20.0, 180.0)])
def test_oblique_without_solid_earth_matches_stormer(lat, azimuth):
    """Z = 60°, arrivals from geomagnetic east (A = 0) and west (A = 180°), no solid Earth (as the approved 2a
    criterion, docs/NOTES.md 2026-12-01). Scan starts at 1.1 × R_S (east cutoffs are ~2× the vertical)."""
    B0_T, M = _axial()
    field = DipoleField(np.array([0.0, 0.0, -1.0]), B0_T)
    x0, u0 = _start(lat, 60.0, azimuth)
    R_S = float(stormer_cutoff_GV(lat, R0_A, M, 60.0, azimuth))
    scan = scan_rigidity(field, x0, u0, 1.1 * R_S, n_workers=8, earth="none")
    c = cutoffs(scan)
    print(f"\n[oblique, no Earth] lat={lat} Z=60 A={azimuth} R_S={R_S:.4f} R_U={c['R_U_GV']:.2f} "
          f"R_L={c['R_L_GV']:.2f} R_C={c['R_C_GV']:.2f} rel={(c['R_C_GV'] - R_S) / R_S:+.4%} "
          f"n_trapped={scan.n_trapped} n={len(scan.fates)}")
    assert c["R_L_GV"] >= R_S - 0.01
    assert abs(c["R_C_GV"] - R_S) / R_S <= 0.01
