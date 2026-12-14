"""Unit tests for scripts/model_spread_asymmetry.py (synthetic fluxes with known asymmetries)."""
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "model_spread_asymmetry", Path(__file__).resolve().parents[1] / "scripts" / "model_spread_asymmetry.py")
ms = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ms)


def _flux(n, s):
    """Directions at Z 0 and 30; I_gt1 = I_gt0p3; only N (Az 0) and S (Az 180) differ."""
    d = {(0.0, 0.0): {"I_gt1": 1.0, "I_gt0p3": 1.0}}
    for az, v in ((0.0, n), (90.0, 1.0), (180.0, s), (270.0, 1.0)):
        d[(30.0, az)] = {"I_gt1": v, "I_gt0p3": v}
    return d


def test_asymmetry_rows_known_values():
    rows = ms.asymmetry_rows("m", _flux(0.9, 1.1), _flux(1.0, 1.0))
    r = [x for x in rows if x["column"] == "I_gt1"]
    assert len(r) == 1 and r[0]["zenith_deg"] == 30.0  # vertical excluded
    assert r[0]["A_NS_igrf"] == pytest.approx(0.1, abs=1e-12)
    assert r[0]["A_NS_dipole"] == pytest.approx(0.0, abs=1e-12)
    assert r[0]["A_NS_field"] == pytest.approx(0.1, abs=1e-12)


def test_spread_min_max_and_labels():
    rows = ms.asymmetry_rows("a", _flux(0.9, 1.1), _flux(1.0, 1.0)) + \
        ms.asymmetry_rows("b", _flux(0.8, 1.2), _flux(0.95, 1.05))
    lo, hi, llo, lhi = ms.spread(rows)[("I_gt1", 30.0)]["A_NS_igrf"]
    assert (lo, hi, llo, lhi) == (pytest.approx(0.1), pytest.approx(0.2), "a", "b")
    lo, hi, _, _ = ms.spread(rows)[("I_gt1", 30.0)]["A_NS_field"]
    assert lo == pytest.approx(0.1) and hi == pytest.approx(0.15)


def test_mismatched_direction_sets_raise():
    f = _flux(1.0, 1.0)
    g = dict(f)
    g.pop((30.0, 90.0))
    with pytest.raises(ValueError):
        ms.asymmetry_rows("x", f, g)
