"""Unit tests for scripts/abstract_checks.py (pure post-processing; synthetic inputs with known answers)."""
import importlib.util
import math
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "abstract_checks", Path(__file__).resolve().parents[1] / "scripts" / "abstract_checks.py")
ac = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ac)


def test_field_effect_extremes_known_values():
    dip = {(60.0, 0.0): 10.0, (60.0, 90.0): 20.0, (60.0, 180.0): 10.0, (0.0, 0.0): 5.0}
    ig = {(60.0, 0.0): 12.0, (60.0, 90.0): 20.0, (60.0, 180.0): 7.0, (0.0, 0.0): 4.0}
    e = ac.field_effect_extremes(ig, dip)
    assert list(e) == [60.0]  # vertical excluded
    assert e[60.0]["max_rel"] == pytest.approx(0.2, abs=1e-12) and e[60.0]["az_max"] == 0.0
    assert e[60.0]["min_rel"] == pytest.approx(-0.3, abs=1e-12) and e[60.0]["az_min"] == 180.0


def test_field_effect_rejects_mismatched_grids():
    with pytest.raises(ValueError):
        ac.field_effect_extremes({(15.0, 0.0): 1.0}, {(15.0, 15.0): 1.0})


def test_difference_stats_known_values():
    a = {(0.0, 0.0): 1.0, (15.0, 0.0): 2.0, (15.0, 90.0): 3.0}
    b = {(0.0, 0.0): 1.0, (15.0, 0.0): 2.3, (15.0, 90.0): 2.9, (30.0, 0.0): 9.0}
    s = ac.difference_stats(a, b)
    assert s["n"] == 3
    assert s["max_abs"] == pytest.approx(0.3, abs=1e-12) and s["at"] == (15.0, 0.0)
    assert s["rms"] == pytest.approx(math.sqrt((0.09 + 0.01) / 3), abs=1e-12)
    assert s["mean"] == pytest.approx(-0.2 / 3, abs=1e-12)
