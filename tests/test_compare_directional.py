"""Tests for scripts/compare_directional.py (pure comparison of directional cutoff and flux tables).

References are identities on synthetic tables (no physics values). Tolerances fixed before running the code.
"""
import csv
import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "compare_directional", Path(__file__).resolve().parents[1] / "scripts" / "compare_directional.py")
cd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cd)


def _write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    return path


def _cut(tmp_path, name, rows):
    return _write(tmp_path / name, ["point", "zenith_deg", "azimuth_deg", "R_U_GV", "R_L_GV", "R_C_GV"], rows)


def test_read_cutoffs_normalises_azimuth_360(tmp_path):
    p = _cut(tmp_path, "c.csv", [["x", "30", "360", "10", "9", "9.5"]])
    t = cd.read_cutoffs(p)
    assert (30.0, 0.0) in t and t[(30.0, 0.0)]["R_C_GV"] == 9.5


def test_field_method_table_ratios_and_penumbra(tmp_path):
    ig = {(30.0, 0.0): {"R_U_GV": 15.0, "R_L_GV": 14.0, "R_C_GV": 14.5}}
    di = {(30.0, 0.0): {"R_U_GV": 15.0, "R_L_GV": 15.0, "R_C_GV": 15.0}}
    st = {(30.0, 0.0): 13.0}
    row = cd.field_method_table(ig, di, st)[0]
    assert row["field_effect_rel"] == pytest.approx(14.5 / 15.0 - 1, abs=1e-12)
    assert row["method_effect_rel"] == pytest.approx(15.0 / 13.0 - 1, abs=1e-12)
    assert row["penumbra_igrf_GV"] == pytest.approx(1.0, abs=1e-12)


def test_missing_directions_raise(tmp_path):
    ig = {(30.0, 0.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 1}, (30.0, 180.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 1}}
    di = {(30.0, 0.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 1}}
    with pytest.raises(ValueError, match="direction"):
        cd.field_method_table(ig, di, {})


def test_muon_asymmetry_sign_convention():
    rows = {(30.0, 0.0): {"I_gt1": 1.0}, (30.0, 180.0): {"I_gt1": 3.0},
            (30.0, 90.0): {"I_gt1": 2.0}, (30.0, 270.0): {"I_gt1": 2.0}}
    a = cd.muon_asymmetry(rows, "I_gt1")
    assert a[30.0]["NS"] == pytest.approx(0.5, abs=1e-12)   # (I_S - I_N)/(I_S + I_N)
    assert a[30.0]["EW"] == pytest.approx(0.0, abs=1e-12)   # (I_W - I_E)/(I_W + I_E)


def test_incomplete_cutoff_run_is_refused(tmp_path):
    p = _cut(tmp_path, "c.csv", [["x", "0", "0", "1", "1", "1"]])
    with pytest.raises(ValueError, match="expected 33"):
        cd.read_cutoffs(p, expected=33)


def test_code_to_code_max_difference():
    ours = {(30.0, 0.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 10.0}, (30.0, 90.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 12.0}}
    otso = {(30.0, 0.0): 10.05, (30.0, 90.0): 11.8}
    d = cd.max_abs_difference(ours, otso)
    assert d["max_abs_GV"] == pytest.approx(0.2, abs=1e-12) and d["at"] == (30.0, 90.0)


def test_muon_asymmetry_east_west_sign():
    """Review 2026-12-04 item 6: a non-zero A_EW = (I_W - I_E)/(I_W + I_E)."""
    rows = {(30.0, 0.0): {"I_gt1": 2.0}, (30.0, 180.0): {"I_gt1": 2.0},
            (30.0, 90.0): {"I_gt1": 1.0}, (30.0, 270.0): {"I_gt1": 3.0}}
    assert cd.muon_asymmetry(rows, "I_gt1")[30.0]["EW"] == pytest.approx(0.5, abs=1e-12)


def test_stormer_vertical_missing_does_not_crash():
    ig = {(0.0, 0.0): {"R_U_GV": 1, "R_L_GV": 1, "R_C_GV": 1.0}}
    rows = cd.field_method_table(ig, ig, {})
    assert rows[0]["R_Stormer_GV"] == "" and cd.format_vertical(rows[0]).startswith("Vertical:")
