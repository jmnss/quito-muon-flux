"""Tests for the pure helpers of scripts/otso_directional.py (OTSO itself lives in .venv-otso and is not imported here).

References (closed forms / identities, no literature values):
- A Custom Gauss list truncated at degree 1 must carry exactly the epoch's (g10, g11, h11) from our reader, i.e. the
  centred dipole of cutoff.field.IGRFField.dipole(); all other entries zero by OTSO's indexing n(n+1)/2 + m.
- The N–S difference is R(Az=0) − R(Az=180) and the E–W difference R(Az=90) − R(Az=270), per zenith.
Tolerances fixed before running the code.
"""
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "otso_directional", Path(__file__).resolve().parents[1] / "scripts" / "otso_directional.py")
od = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(od)


def test_degree1_custom_gauss_is_the_igrf_dipole():
    from cutoff.field import IGRFField
    g10, g11, h11 = IGRFField(2027.0).g10_g11_h11_nT
    g, h, N = od.gauss_lists(2027.0, None, max_degree=1)
    assert N == 1
    assert g == pytest.approx([0.0, g10, g11], abs=1e-9)
    assert h == pytest.approx([0.0, 0.0, h11], abs=1e-9)


def test_full_degree_lists_have_triangular_length():
    g, h, N = od.gauss_lists(2027.0, None, max_degree=13)
    assert N == 13
    assert len(g) == len(h) == (N + 1) * (N + 2) // 2


def test_axis_differences():
    table = {(30.0, 0.0): 19.0, (30.0, 180.0): 12.0, (30.0, 90.0): 25.0, (30.0, 270.0): 9.0}
    d = od.axis_differences(table, 30.0)
    assert d["NS_GV"] == pytest.approx(7.0, abs=1e-12)
    assert d["EW_GV"] == pytest.approx(16.0, abs=1e-12)
