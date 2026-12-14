"""Tests for scripts/feasibility_ns_telescope.py (two-paddle coincidence telescope, N-S and E-W pairs).

Identities (no physics values): an azimuthally symmetric intensity gives A_NS = A_EW = 0 exactly (mirror-image
samples with the same seed); A_NS = (S - N)/(S + N) and A_EW = (W - E)/(W + E). Tolerances fixed before running.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "feasibility_ns_telescope", Path(__file__).resolve().parents[1] / "scripts" / "feasibility_ns_telescope.py")
ft = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ft)


def _map(f):
    Z = np.array([0.0, 15.0, 30.0, 45.0, 60.0])
    Az = np.arange(0.0, 360.0, 45.0)
    I = np.array([[f(z, a) for a in Az] for z in Z])
    return ft.IntensityMap(Z, Az, I)


def test_symmetric_map_gives_zero_asymmetries():
    m = _map(lambda z, a: np.cos(np.radians(z)) ** 2 + 0.05)
    out = ft.pair_asymmetries(m, 30.0, 20.0, 20.0, n=100_000, seed=1)
    assert out["A_NS"] == pytest.approx(0.0, abs=1e-12) and out["A_EW"] == pytest.approx(0.0, abs=1e-12)


@pytest.mark.xfail(strict=True, reason="premise wrong (2026-12-04): E and W tilts are related by a 180 deg rotation, "
                   "not a mirror, so common random numbers do not make A_EW exactly 0 for this map (only in "
                   "expectation). Kept as a record (LOG.md); replaced by test_rotating_map_by_180_flips_A_NS.")
def test_sign_convention_south_brighter():
    m = _map(lambda z, a: 1.0 + 0.5 * np.cos(np.radians(a - 180.0)) * np.sin(np.radians(z)))
    out = ft.pair_asymmetries(m, 30.0, 20.0, 20.0, n=100_000, seed=2)
    assert out["A_NS"] > 0 and out["A_EW"] == pytest.approx(0.0, abs=1e-12)


def test_south_brighter_gives_positive_A_NS():
    m = _map(lambda z, a: 1.0 + 0.5 * np.cos(np.radians(a - 180.0)) * np.sin(np.radians(z)))
    assert ft.pair_asymmetries(m, 30.0, 20.0, 20.0, n=100_000, seed=2)["A_NS"] > 0


def test_rotating_map_by_180_flips_A_NS():
    """Exact identity: N and S tilts are related by a 180 deg rotation about the vertical, so with the same seed
    the S rate of map f equals the N rate of f rotated by 180 deg; hence A_NS(f rotated) = -A_NS(f)."""
    f = lambda z, a: 1.0 + 0.3 * np.cos(np.radians(a - 200.0)) * np.sin(np.radians(z)) + 0.1 * np.cos(np.radians(2 * a))
    g = lambda z, a: f(z, a + 180.0)
    A_f = ft.pair_asymmetries(_map(f), 45.0, 20.0, 20.0, n=100_000, seed=3)["A_NS"]
    A_g = ft.pair_asymmetries(_map(g), 45.0, 20.0, 20.0, n=100_000, seed=3)["A_NS"]
    assert A_g == pytest.approx(-A_f, abs=1e-12)


def test_west_brighter_gives_positive_A_EW():
    """Review 2026-12-04 item 6: active sign check of A_EW = (W - E)/(W + E) with a non-zero value."""
    m = _map(lambda z, a: 1.0 + 0.5 * np.cos(np.radians(a - 270.0)) * np.sin(np.radians(z)))
    out = ft.pair_asymmetries(m, 30.0, 20.0, 20.0, n=100_000, seed=4)
    assert out["A_EW"] > 0.05
