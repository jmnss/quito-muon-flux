"""Muon bending in the geomagnetic field inside the atmosphere (T18; first-order estimate, NOTES.md 2026-12-09).
Tolerances fixed before the first run."""
import math

import numpy as np
import pytest
import scipy.constants as sc

from flux import bending as bd


def test_bend_constant_is_c_over_1e9():
    """1/r = k B / p with p in GeV/c and B in T: k = c / 1e9 (from p = q B r, q = e)."""
    assert bd.K_GEV_PER_T_M == pytest.approx(sc.c / 1e9, rel=1e-15)


@pytest.mark.parametrize("A", [270.0, 90.0, 0.0, 180.0])
def test_zenith_rate_factor_matches_finite_difference(A):
    """(u x B)·dU/dZ: rate of change of the zenith of the source direction per unit k q B ds / p (numerical check)."""
    B = np.array([-300.0, 27000.0, 9000.0]) * 1e-9          # east, north, up (T); arbitrary
    Z, ds = math.radians(45.0), 1e-6
    u = bd.source_unit(45.0, A)
    u2 = u + ds * np.cross(u, B) / np.linalg.norm(B)       # du/ds = (k q / p) u x B, with k q / p = 1/|B|
    z2 = math.acos(u2[2] / np.linalg.norm(u2))
    assert (z2 - Z) / ds == pytest.approx(bd.zenith_rate_factor(45.0, A, B) / np.linalg.norm(B), rel=1e-4)


def test_lipari_sign_positive_from_west_flattens():
    """Lipari2000 p. 6: positive particles traveling east (arriving from the west) are bent up (zenith grows)."""
    assert bd.zenith_rate_factor(45.0, 270.0, np.array([0.0, 27e-6, 0.0])) > 0
    assert bd.zenith_rate_factor(45.0, 90.0, np.array([0.0, 27e-6, 0.0])) < 0


def test_path_integral_constant_loss_uniform_density():
    """Uniform density rho and constant dE/dX = a, massless: p(s) = p_g + a rho s, so int ds/p = ln(1 + a rho L/p_g)/(a rho)."""
    rho_gcm3, a, H_m, pg = 1.2e-3, 2.0e-3, 10_000.0, 2.0
    Xv = lambda h_m: rho_gcm3 * 100.0 * (H_m - h_m)          # vertical depth (g/cm2) above altitude h
    J = bd.path_integral_m_per_GeV(pg, 0.0, H_m, 0.0, Xv, lambda E: a, mass_GeV=0.0)
    L_cm = H_m * 100.0
    assert J == pytest.approx(math.log(1 + a * rho_gcm3 * L_cm / pg) / (a * rho_gcm3) / 100.0, rel=1e-5)


def test_path_integral_inclined_is_longer():
    Xv = lambda h_m: 1e-3 * 100.0 * (20_000.0 - h_m)
    J0 = bd.path_integral_m_per_GeV(2.0, 0.0, 15_000.0, 2320.0, Xv, lambda E: 2e-3)
    J45 = bd.path_integral_m_per_GeV(2.0, 45.0, 15_000.0, 2320.0, Xv, lambda E: 2e-3)
    assert J45 > J0


def test_asymmetry_shift_linear_limit():
    """Small bending: A_EW shift ≈ |dlnI/dZ| (f+ d+ - f- d-), for an azimuth-independent I(Z) = cos^n Z."""
    n, Z = 2.0, 45.0
    I = lambda z_deg, a_deg: math.cos(math.radians(z_deg)) ** n
    fp, dp, dm = 0.55, 0.01, 0.01                          # radians
    got = bd.asymmetry_shift(I, Z, "EW", {+1: (fp, dp), -1: (1 - fp, dm)}, B_enu=np.array([0.0, 1.0, 0.0]))
    dlnI = n * math.tan(math.radians(Z))                   # |d ln I / dZ| per radian
    assert got == pytest.approx(dlnI * (fp * dp - (1 - fp) * dm), rel=0.02)


def test_weighted_mean_above_threshold():
    p = np.array([0.5, 1.0, 2.0, 3.0])
    w = np.array([10.0, 1.0, 1.0, 1.0])
    J = np.array([100.0, 1.0, 2.0, 3.0])
    assert bd.weighted_mean(p, w, J, p_min=1.0) == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize("p_min", [1.0, 1.1, 1.2])
def test_weighted_mean_threshold_between_nodes(p_min):
    """p_min between two grid nodes (audit 2026-12-13, R1-G1/R1-C1). Closed form for w = p^-2, J = 1/p on [a, b]:
    <J> = (a^-2 - b^-2) / (2 (a^-1 - b^-1)) = (a^-1 + b^-1) / 2. Tolerance fixed before the fix: 1e-4."""
    p = 0.9913 * (1.2231 / 0.9913) ** np.arange(0, 30)     # spacing of the MCEq grid around 1 GeV/c
    assert bd.weighted_mean(p, p ** -2.0, 1.0 / p, p_min) == pytest.approx((1 / p_min + 1 / p[-1]) / 2, rel=1e-4)


def test_weighted_mean_rejects_threshold_below_grid():
    with pytest.raises(ValueError):
        bd.weighted_mean([1.0, 2.0], [1.0, 1.0], [1.0, 1.0], p_min=0.5)
