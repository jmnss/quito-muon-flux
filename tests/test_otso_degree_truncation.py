"""Pure helpers of scripts/otso_degree_truncation.py, and the coefficient truncation it relies on."""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
_spec = importlib.util.spec_from_file_location("otso_degree_truncation", ROOT / "scripts" / "otso_degree_truncation.py")
td = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(td)


def test_ns_fraction_limits():
    assert td.ns_fraction(1.8, 1.8, 7.4) == pytest.approx(0.0)
    assert td.ns_fraction(7.4, 1.8, 7.4) == pytest.approx(1.0)
    assert td.ns_fraction(4.6, 1.8, 7.4) == pytest.approx(0.5)
    with pytest.raises(ZeroDivisionError):
        td.ns_fraction(1.0, 2.0, 2.0)


def test_ns_difference_and_max_abs_diff():
    t = {(60.0, 0.0): 19.0, (60.0, 180.0): 12.0}
    assert td.ns_difference(t, 60.0) == pytest.approx(7.0)
    d, k = td.max_abs_diff(t, {(60.0, 0.0): 19.0, (60.0, 180.0): 12.3})
    assert d == pytest.approx(0.3) and k == (60.0, 180.0)
    with pytest.raises(ValueError):
        td.max_abs_diff(t, {(60.0, 0.0): 1.0})


def test_truncated_coefficients_are_prefix_of_full():
    """custom_gauss_lists(max_degree=N) keeps n <= N unchanged (length (N+1)(N+2)/2) and drops the rest."""
    from otso_crosscheck import custom_gauss_lists
    g13, h13, N13 = custom_gauss_lists(2027.0, None, max_degree=13)
    g2, h2, N2 = custom_gauss_lists(2027.0, None, max_degree=2)
    assert N13 == 13 and N2 == 2
    assert len(g2) == 6 and g2 == g13[:6] and h2 == h13[:6]


def test_manifest_inputs_include_the_coefficient_file():
    """External audit 2026-12-07 (IM-6): the Gauss coefficients are an input of the run and must be hashed."""
    names = [Path(p).name for p in td.input_files(Path("runs/ref"), 2027.0, None)]
    assert names == ["otso_skymap_dipole_ours_dR0.01.csv", "otso_skymap_igrf_ours_dR0.01.csv", "sites.yaml", "IGRF14.shc"]
    assert Path(td.input_files(Path("runs/ref"), 2027.0, None)[-1]).is_file()
