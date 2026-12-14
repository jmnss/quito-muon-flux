"""Tests for the pure helpers of scripts/otso_trajectories.py (OTSO itself is not imported here).

Closed forms: geocentric lat/lon/r of Cartesian points; a centred dipole's |B| on its magnetic equator at radius r is
B0 / r^3. Tolerances fixed before running the code.
"""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "otso_trajectories", Path(__file__).resolve().parents[1] / "scripts" / "otso_trajectories.py")
ot = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ot)


def test_geo_to_latlon():
    lat, lon, r = ot.geo_to_latlon(np.array([[0.0, -2.0, 0.0], [1.0, 0.0, 1.0]]))
    assert lat == pytest.approx([0.0, 45.0], abs=1e-12)
    assert lon == pytest.approx([-90.0, 0.0], abs=1e-12)
    assert r == pytest.approx([2.0, math.sqrt(2.0)], abs=1e-12)


def test_min_B_on_dipole_equator():
    from cutoff.field import DipoleField
    f = DipoleField([0.0, 0.0, -1.0], 3.0e-5)
    pts = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    info = ot.field_along(pts, f, r_max=2.5)
    assert info["min_B_nT"] == pytest.approx(3.0e-5 / 8 * 1e9, rel=1e-12)
    assert info["n_points"] == 2


def test_anomaly_ratio_is_one_for_identical_fields():
    from cutoff.field import DipoleField
    f = DipoleField([0.0, 0.0, -1.0], 3.0e-5)
    pts = np.array([[1.1, 0.0, 0.0], [0.0, 1.2, 0.3], [3.0, 0.0, 0.0]])
    info = ot.anomaly_along(pts, f, f, r_max=1.5)
    assert info["min_ratio"] == pytest.approx(1.0, abs=1e-12) and info["n_points"] == 2


def test_anomaly_ratio_halved_field():
    from cutoff.field import DipoleField
    f = DipoleField([0.0, 0.0, -1.0], 3.0e-5)
    g = DipoleField([0.0, 0.0, -1.0], 1.5e-5)
    info = ot.anomaly_along(np.array([[1.1, 0.0, 0.0]]), g, f, r_max=1.5)
    assert info["min_ratio"] == pytest.approx(0.5, abs=1e-12)
