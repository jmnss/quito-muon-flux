import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
UTC4 = ["1995-01-01T00:00", "1995-01-01T06:00", "1995-01-01T12:00", "1995-01-01T18:00"]
CFG = {"tolerance_GV": 0.1, "epoch": 1995.0, "configuration": {"utc": UTC4}}


def _mod():
    spec = importlib.util.spec_from_file_location("gate_2c", ROOT / "scripts" / "gate_2c.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _ours(tmp_path, utcs, extra=""):
    p = tmp_path / "ours.csv"
    lines = ["point,lat_deg,lon_deg,epoch_year,kp,utc,external,zenith_deg,R_C_GV"]
    for i, u in enumerate(utcs):
        lines.append(f"p{i},0,270,1995.0,0.0,{u}:00,T89c,0.0,{10.90 + 0.1 * (i % 2)}")
    p.write_text("\n".join(lines) + "\n" + extra)
    return p


def _ref(tmp_path):
    ref = tmp_path / "ref.csv"
    ref.write_text("# c\nlat_deg,lon_E_deg,kp,R_C_GV\n0,270,0,10.93\n")
    return ref


def test_published_gate_averages_over_the_four_ut(tmp_path):
    res, tol = _mod().gate_published(_ours(tmp_path, UTC4), CFG, _ref(tmp_path))
    (k, m, n, r, d, ok), = res
    assert k == (0.0, 270.0, 0.0) and n == 4 and abs(m - 10.95) < 1e-12 and ok


def test_published_gate_fails_on_incomplete_run(tmp_path):
    res, _ = _mod().gate_published(_ours(tmp_path, UTC4[:2]), CFG, _ref(tmp_path))
    assert res[0][-1] is False


def test_published_gate_rejects_wrong_rows(tmp_path):
    bad = "q,0,270,1995.0,0.0,1995-01-01T00:00:00,none,0.0,10.9\n"
    with pytest.raises(ValueError):
        _mod().gate_published(_ours(tmp_path, UTC4, extra=bad), CFG, _ref(tmp_path))


def test_otso_gate_requires_same_point_set(tmp_path):
    ours = tmp_path / "o.csv"; otso = tmp_path / "t.csv"
    ours.write_text("point,epoch_year,R_C_GV\np1,2027.0,12.30\np2,2027.0,12.00\n")
    otso.write_text("point,epoch_year,R_C_GV\np1,2027.0,12.31\np2,2027.0,12.20\np3,2027.0,12.0\n")
    res, _ = _mod().gate_otso(ours, otso, {"tolerance_GV": 0.1}, n_expected=3)
    assert [r[-1] for r in res] == [True, False, False]
    res2, _ = _mod().gate_otso(ours, ours, {"tolerance_GV": 0.1}, n_expected=3)
    assert len(res2) == 3 and not all(r[-1] for r in res2)      # fewer points than declared -> fail
