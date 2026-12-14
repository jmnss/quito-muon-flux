"""Smoke tests of scripts/fig_directional.py (figures build from synthetic tables; no physics values)."""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("fig_directional", ROOT / "scripts" / "fig_directional.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _tab(scale):
    t = {(0.0, 0.0): 12.0 * scale}
    for z in (15.0, 30.0, 45.0):
        for a in range(0, 360, 45):
            t[(z, float(a))] = scale * (12.0 + z / 10 * (1 + 0.5 * __import__("math").sin(__import__("math").radians(a))))
    return t


def test_reader_handles_otso_and_ours(tmp_path):
    m = _mod()
    o = tmp_path / "o.csv"
    o.write_text("Zenith,Azimuth,Ru [GV],Rc [GV],Rl [GV],PTF\n30,360,10,9.5,9,0\n")
    c = tmp_path / "c.csv"
    c.write_text("point,zenith_deg,azimuth_deg,R_U_GV,R_L_GV,R_C_GV\nx,30,90,10,9,9.7\n")
    assert m.read_rc(o) == {(30.0, 0.0): 9.5}
    assert m.read_rc(c) == {(30.0, 90.0): 9.7}


def test_figures_build():
    m = _mod()
    ig, di = _tab(1.0), _tab(1.1)
    st = {k: v * 0.95 for k, v in di.items()}
    f1 = m.fig_skymaps(ig, di)
    assert len([a for a in f1.axes if a.name == "polar"]) == 3
    f2 = m.fig_axis_differences(ig, di, st)
    assert len(f2.axes) == 2 and all(len(a.lines) >= 3 for a in f2.axes)
    rows = [{"column": c, "zenith_deg": z, "A_NS_igrf": 0.02, "A_NS_dipole": 0.005} for c in ("I_gt0p3", "I_gt1")
            for z in (15.0, 30.0, 45.0)]
    f3 = m.fig_muon_asymmetry(rows)
    assert len(f3.axes) == 2 and all(len(a.lines) >= 2 for a in f3.axes)


def test_spread_by_zenith_and_band_figure():
    m = _mod()
    mrows = [{"model": md, "column": "I_gt1", "zenith_deg": "30.0", "A_NS_igrf": v, "A_NS_dipole": "0.007"}
             for md, v in (("a", "0.020"), ("b", "0.025"), ("c", "0.022"))]
    sp = m.spread_by_zenith(mrows, "I_gt1", "A_NS_igrf")
    assert set(sp) == {30.0}
    assert abs(sp[30.0][0] - 2.0) < 1e-9 and abs(sp[30.0][1] - 2.5) < 1e-9
    assert m.spread_by_zenith(mrows, "I_gt0p3", "A_NS_igrf") == {}
    rows = [{"column": c, "zenith_deg": z, "A_NS_igrf": "0.02", "A_NS_dipole": "0.007"}
            for c in ("I_gt1", "I_gt0p3") for z in ("15.0", "30.0")]
    fig = m.fig_muon_asymmetry(rows, mrows)
    assert fig is not None


def test_spread_labels_keeps_a_minimum_gap_and_the_order():
    """End-of-line labels closer than ``gap`` are pushed apart symmetrically (seen on 2026-12-08: +17.4 and +16.7 GV
    overprinted); labels already far apart do not move."""
    fd = _mod()
    assert fd.spread_labels([7.35, 1.80, -0.18], 1.0) == [7.35, 1.80, -0.18]
    y = fd.spread_labels([16.65, 19.45, 17.44], 1.0)
    assert y[1] == 19.45 and y[2] - y[0] == pytest.approx(1.0)
    assert (y[0] + y[2]) / 2 == pytest.approx((16.65 + 17.44) / 2)


def test_axis_difference_labels_show_two_decimals():
    """7.35 GV (a multiple of the 0.05 GV step) must not be printed as +7.4."""
    fd = _mod()
    R = {(60.0, a): r for a, r in ((0.0, 19.2), (180.0, 11.85), (90.0, 25.95), (270.0, 9.3))}
    fig = fd.fig_axis_differences(R, R, R)
    assert "+7.35" in {t.get_text() for t in fig.axes[0].texts}
