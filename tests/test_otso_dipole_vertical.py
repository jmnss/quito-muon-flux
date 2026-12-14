"""Pure helpers of scripts/otso_dipole_vertical.py (audit ME-5: solid-Earth excess over Störmer, our tracer vs OTSO)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))


def test_axial_gauss_lists_are_our_axial_dipole():
    """OTSO must receive the same field our tracer uses: moment along −z with equatorial field B0."""
    from cutoff.field import DipoleField, IGRFField
    from otso_dipole_vertical import axial_gauss_lists
    g, h, N = axial_gauss_lists(29700.0)
    assert N == 1 and g == [0.0, -29700.0, 0.0] and h == [0.0, 0.0, 0.0]
    f = IGRFField(2027.0, max_degree=1)
    f._g[1][0], f._g[1][1], f._h[1][1] = g[1], g[2], h[2]
    dip = DipoleField(np.array([0.0, 0.0, -1.0]), 29700.0e-9)
    for x in ([1.1, 0.2, 0.5], [-0.3, 2.0, -1.0]):
        assert np.allclose(f.B_T(np.array(x)), dip.B_T(np.array(x)), rtol=1e-12)


def test_verdict_compares_codes_not_stormer():
    from otso_dipole_vertical import TOL_GV, agreement
    ours, otso = {0.0: 14.10, 20.0: 12.44}, {0.0: 14.10, 20.0: 12.44 + TOL_GV}
    assert agreement(ours, otso) == (True, pytest.approx({0.0: 0.0, 20.0: -TOL_GV}))
    assert agreement(ours, {0.0: 14.10, 20.0: 12.60})[0] is False
    with pytest.raises(ValueError):
        agreement(ours, {0.0: 14.10})
