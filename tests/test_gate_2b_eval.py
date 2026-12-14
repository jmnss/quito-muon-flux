"""scripts/gate_2b_table1a_eval.py: joins our cutoffs with the reference by (lat, lon), applies the fixed gate and the
5 GV-rerun coherence rule (R_U equal, R_C new <= old within 1e-9 GV)."""
import hashlib
import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("g", Path(__file__).resolve().parents[1] / "scripts" / "gate_2b_table1a_eval.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)

HDR = "point,lat_deg,lon_deg,epoch_year,R_U_GV,R_C_GV\n"


def _setup(tmp_path, new_rc, old_rc, new_ru=(5.0, 5.0)):
    ref = tmp_path / "ref.csv"
    ref.write_text("# c\nlat_deg,lon_E_deg,R_C_GV\n50,0,3.40\n50,15,3.49\n")
    cfg = tmp_path / "gate.yaml"
    cfg.write_text(f"reference: {ref}\nreference_sha256: {hashlib.sha256(ref.read_bytes()).hexdigest()}\n"
                   "quantity: R_C_GV\ntolerance_GV: 0.1\npass_rule: all\n")
    for name, rcs, rus in (("new", new_rc, new_ru), ("old", old_rc, (5.0, 5.0))):
        d = tmp_path / name
        d.mkdir()
        (d / "cutoffs.csv").write_text(HDR + "".join(f"p{i},50,{lon},2015.0,{ru},{rc}\n"
                                                     for i, (lon, rc, ru) in enumerate(zip((0, 15), rcs, rus))))
    return cfg, tmp_path / "new", tmp_path / "old"


def test_pass_and_coherent(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.41))
    res = g.evaluate(cfg, [n], [o])
    assert res["gate_pass"] and res["coherent"] and res["n"] == 2
    assert res["max_abs_delta_GV"] == pytest.approx(0.09, abs=1e-12)


def test_fail_tolerance(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.51, 3.40), (3.51, 3.40))
    assert not g.evaluate(cfg, [n], [o])["gate_pass"]


def test_incoherent_when_new_rc_higher_or_ru_differs(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.42), (3.45, 3.41))
    assert not g.evaluate(cfg, [n], [o])["coherent"]
    (tmp_path / "b").mkdir()
    cfg, n, o = _setup(tmp_path / "b", (3.45, 3.40), (3.45, 3.40), new_ru=(5.0, 5.1))
    assert not g.evaluate(cfg, [n], [o])["coherent"]


def test_reference_hash_checked(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    cfg.write_text(cfg.read_text().replace("reference_sha256: ", "reference_sha256: 0"))
    with pytest.raises(ValueError, match="sha256"):
        g.evaluate(cfg, [n], [o])


def test_missing_point_fails_all_rule(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    lines = (n / "cutoffs.csv").read_text().splitlines()
    (n / "cutoffs.csv").write_text("\n".join(lines[:-1]) + "\n")
    assert not g.evaluate(cfg, [n], [o])["gate_pass"]


# Audit 2026-12-09 (R1-G5, R1-C4): duplicates, epoch, zenith, pass_rule and unpaired points are explicit.
def test_duplicate_point_across_runs_raises(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    with pytest.raises(ValueError, match="duplicate"):
        g.evaluate(cfg, [n, n], [o])


def test_epoch_must_match_config(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    cfg.write_text(cfg.read_text() + "epoch: 2010.0\n")
    with pytest.raises(ValueError, match="epoch"):
        g.evaluate(cfg, [n], [o])


def test_non_vertical_row_raises(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    rows = (n / "cutoffs.csv").read_text().splitlines()
    (n / "cutoffs.csv").write_text(rows[0] + ",zenith_deg\n" + rows[1] + ",0.0\n" + rows[2] + ",15.0\n")
    with pytest.raises(ValueError, match="zenith"):
        g.evaluate(cfg, [n], [o])


def test_unknown_pass_rule_raises(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    cfg.write_text(cfg.read_text().replace("pass_rule: all", "pass_rule: most"))
    with pytest.raises(ValueError, match="pass_rule"):
        g.evaluate(cfg, [n], [o])


def test_unpaired_points_are_listed(tmp_path):
    cfg, n, o = _setup(tmp_path, (3.45, 3.40), (3.45, 3.40))
    lines = (o / "cutoffs.csv").read_text().splitlines()
    (o / "cutoffs.csv").write_text("\n".join(lines[:-1]) + "\n")
    res = g.evaluate(cfg, [n], [o])
    assert res["unpaired"] == [(50.0, 15.0)] and not res["coherent"]
