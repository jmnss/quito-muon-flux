"""Relativistic back-tracer (Task 6). Tolerances fixed before implementation (docs/plan.md, Task 6)."""
import math

import numpy as np
import pytest

from cutoff.constants import A_REF_KM, A_REF_M, C_M_S
from cutoff.coords import geodetic_altitude_km, geodetic_to_cartesian_a, geodetic_up_unit
from cutoff.field import DipoleField, IGRFField
from cutoff.stormer import dipole_M_GV, stormer_vertical_GV
from cutoff.tracer import TraceResult, trace

EPOCH = 2027.0
R0_SPHERE_A = 1.0 + 20.0 / A_REF_KM          # 20 km above the sphere of radius a


class UniformField:
    def __init__(self, B_T):
        self.B = np.array([0.0, 0.0, B_T])

    def B_T(self, x_a):
        return self.B


@pytest.fixture(scope="module")
def axial():
    """Axial centred dipole with B0 of IGRF-14 at 2027.0 (moment along -z, like the Earth)."""
    g10, g11, h11 = IGRFField(EPOCH).g10_g11_h11_nT
    B0_T = math.sqrt(g10**2 + g11**2 + h11**2) * 1e-9
    M_GV = dipole_M_GV(g10, g11, h11)
    return DipoleField(np.array([0.0, 0.0, -1.0]), B0_T), M_GV


def _equator_start():
    return np.array([R0_SPHERE_A, 0.0, 0.0]), np.array([1.0, 0.0, 0.0])


def test_uniform_field_gyroradius():
    """Uniform B z-hat, charge +1, u = x-hat: du/ds = k (x-hat × z-hat) = −k y-hat, so the circle of radius
    r = R/(cB) is centred at (0, −r, 0). After half a turn the particle is at (0, −2r, 0); after a full turn
    it is back at the start."""
    B_T, R_GV = 1e-5, 1.0
    r_gyro_a = R_GV * 1e9 / (C_M_S * B_T) / A_REF_M
    x0 = np.array([0.0, 0.0, 0.0]); u0 = np.array([1.0, 0.0, 0.0])
    kw = dict(charge_sign=+1, rtol=1e-10, atol=1e-12, r_escape_a=1e9, earth="none")
    half = trace(UniformField(B_T), x0, u0, R_GV, s_max_a=math.pi * r_gyro_a, **kw)
    assert half.fate == "forbidden_trapped"          # ran to s_max with no escape/crash
    assert np.linalg.norm(half.x_final_a - np.array([0.0, -2 * r_gyro_a, 0.0])) / r_gyro_a <= 1e-6
    full = trace(UniformField(B_T), x0, u0, R_GV, s_max_a=2 * math.pi * r_gyro_a, **kw)
    assert np.linalg.norm(full.x_final_a - x0) / r_gyro_a <= 1e-6


def test_u_norm_conserved(axial):
    field, M = axial
    x0, u0 = _equator_start()
    res = trace(field, x0, u0, 10.0, earth="sphere")
    assert res.max_abs_u_drift <= 1e-8


def test_high_rigidity_escapes(axial):
    field, M = axial
    x0, u0 = _equator_start()
    R_S = stormer_vertical_GV(0.0, R0_SPHERE_A, M)
    assert trace(field, x0, u0, 3 * R_S, earth="sphere").fate == "allowed"


def test_low_rigidity_forbidden(axial):
    field, M = axial
    x0, u0 = _equator_start()
    R_S = stormer_vertical_GV(0.0, R0_SPHERE_A, M)
    assert trace(field, x0, u0, 0.5 * R_S, earth="sphere").fate.startswith("forbidden")


def test_start_on_crash_surface_not_crash(axial):
    """Start exactly on the crash surface (20 km) going up: must not count as a crash at s = 0."""
    field, M = axial
    x0, u0 = _equator_start()
    res = trace(field, x0, u0, 100.0, earth="sphere")
    assert res.fate == "allowed" and res.s_final_a > 1.0


def test_start_on_ellipsoid_crash_surface_not_crash():
    field = IGRFField(EPOCH)
    x0 = geodetic_to_cartesian_a(45.0, 10.0, 20.0)
    res = trace(field, x0, geodetic_up_unit(45.0, 10.0), 100.0, earth="ellipsoid")
    assert res.fate == "allowed" and res.s_final_a > 1.0


def test_trapped_flag(axial):
    field, M = axial
    x0, u0 = _equator_start()
    R_S = stormer_vertical_GV(0.0, R0_SPHERE_A, M)
    res = trace(field, x0, u0, 3 * R_S, s_max_a=0.5, earth="sphere")
    assert res.fate == "forbidden_trapped" and res.s_final_a == pytest.approx(0.5)


def test_result_type(axial):
    field, M = axial
    x0, u0 = _equator_start()
    res = trace(field, x0, u0, 50.0, earth="sphere")
    assert isinstance(res, TraceResult) and res.n_steps > 0


# ---- boundaries of trace() (external audit 2026-12-07, mutations M03/M04: other defaults survived the fast suite).
# Approved criteria (docs/NOTES.md, "Criterios de trayectoria"): crash below 20 km geodetic, escape at 25 a.

def test_default_crash_surface_is_20_km():
    x0, up = geodetic_to_cartesian_a(0.0, 280.0, 20.0), geodetic_up_unit(0.0, 280.0)
    res = trace(IGRFField(EPOCH), x0, up, 5.0)
    assert res.fate == "forbidden_crash"
    assert geodetic_altitude_km(res.x_final_a) == pytest.approx(20.0, abs=0.01)


def test_default_escape_radius_is_25_a(axial):
    field, M = axial
    x0, u0 = _equator_start()
    res = trace(field, x0, u0, 100.0, earth="sphere")
    assert res.fate == "allowed" and np.linalg.norm(res.x_final_a) == pytest.approx(25.0, abs=1e-6)


def test_crash_altitude_changes_the_fate_of_a_grazing_trajectory():
    """Nearly straight line (1e6 GV) from 30 km, aimed below the horizon so that its lowest point is 17.5 km."""
    r0 = 1.0 + 30.0 / A_REF_KM
    dip = math.acos((1.0 + 17.5 / A_REF_KM) / r0)
    u0 = np.array([-math.sin(dip), math.cos(dip), 0.0])
    fate = {h: trace(UniformField(0.0), np.array([r0, 0.0, 0.0]), u0, 1e6, earth="sphere", crash_alt_km=h).fate
            for h in (15.0, 20.0)}
    assert fate == {15.0: "allowed", 20.0: "forbidden_crash"}


def test_escape_radius_changes_the_fate_of_a_wide_orbit():
    """Circle of diameter 15 a in a uniform field: leaves a 10 a sphere, never reaches the default 25 a."""
    R_GV, diameter_a = 100.0, 15.0
    B_T = R_GV * 1e9 / (C_M_S * A_REF_M * diameter_a / 2)
    kw = dict(earth="none", s_max_a=100.0)
    x0, u0 = _equator_start()
    assert trace(UniformField(B_T), x0, u0, R_GV, **kw).fate == "forbidden_trapped"
    assert trace(UniformField(B_T), x0, u0, R_GV, r_escape_a=10.0, **kw).fate == "allowed"
