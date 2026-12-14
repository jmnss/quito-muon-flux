"""Tests for scripts/feasibility_ew.py (feasibility of an east–west muon telescope measurement).

Reference values are closed forms derived here (no literature values):
- Two coaxial parallel squares of side a at separation d >> a: G -> a^4 / d^2 (each area element of the
  first square sees the second under solid angle a^2/d^2, at normal incidence).
- Isotropic intensity I0: rate = I0 * G.
- A = (W - E)/(W + E) with Poisson counts: sigma_A^2 = 4 W E / (W + E)^3 (propagation of errors), which is
  (1 - A^2)/N_tot.
- Azimuthally symmetric intensity map: A = 0.
Tolerances fixed before running the code.
"""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "feasibility_ew", Path(__file__).resolve().parents[1] / "scripts" / "feasibility_ew.py")
few = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(few)


def _flat_map(value=1.0):
    Z = np.array([0.0, 15.0, 30.0, 45.0, 60.0])
    Az = np.arange(0.0, 360.0, 45.0)
    return few.IntensityMap(Z, Az, np.full((Z.size, Az.size), value))


def test_far_field_acceptance_matches_a4_over_d2():
    a_cm, d_cm = 5.0, 200.0
    G = few.telescope_rate(_flat_map(1.0), 0.0, 0.0, a_cm, d_cm, n=400_000, seed=1)["G_cm2sr"]
    assert G == pytest.approx(a_cm**4 / d_cm**2, rel=0.02)


def test_isotropic_rate_is_intensity_times_acceptance():
    out = few.telescope_rate(_flat_map(3.0), 30.0, 90.0, 5.0, 20.0, n=200_000, seed=2)
    assert out["rate_per_cm2"] == pytest.approx(3.0 * out["G_cm2sr"], rel=1e-9)


def test_symmetric_map_gives_zero_asymmetry():
    m = _flat_map(1.0)
    m.logI[:] = np.log(np.cos(np.radians(m.Z)) ** 2 + 0.05)[:, None]
    e = few.telescope_rate(m, 30.0, 90.0, 5.0, 20.0, n=200_000, seed=3)["rate_per_cm2"]
    w = few.telescope_rate(m, 30.0, 270.0, 5.0, 20.0, n=200_000, seed=3)["rate_per_cm2"]
    assert (w - e) / (w + e) == pytest.approx(0.0, abs=1e-9)


def test_sigma_asymmetry_matches_error_propagation():
    W, E = 1200.0, 1000.0
    A = (W - E) / (W + E)
    assert few.sigma_asymmetry(W, E) == pytest.approx(math.sqrt(4 * W * E / (W + E) ** 3), rel=1e-12)
    assert few.sigma_asymmetry(W, E) == pytest.approx(math.sqrt((1 - A**2) / (W + E)), rel=1e-12)


def test_counts_needed_for_target_sigma():
    A, sigma = 0.05, 0.01
    N = few.total_counts_for_sigma(A, sigma)
    assert N == pytest.approx((1 - A**2) / sigma**2, rel=1e-12)


def test_tilt_direction_convention():
    # telescope axis tilted towards Az = 90 (east) at Z = 30: its axis is the arrival-from direction (30, 90)
    Z, Az = few.axis_to_arrival(30.0, 90.0, np.array([0.0]), np.array([0.0]))
    assert Z[0] == pytest.approx(30.0, abs=1e-9) and Az[0] == pytest.approx(90.0, abs=1e-9)
