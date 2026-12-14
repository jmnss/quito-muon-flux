"""Tests for scripts/measurement_systematics.py (how alignment and pressure errors leak into A_NS and A_EW).

References are closed forms derived here; tolerances fixed before running the code.
- I = cos^n(Z): d ln I/dZ = -n tan Z. The script interpolates ln I linearly in ln cos Z, so this map is exact.
- Floor tilt eps towards the second direction's side (rotating the telescope by 180 deg on a tilted floor): one arm at Z + eps,
  the other at Z - eps. For an azimuthally symmetric cos^n map A(eps) = tanh(x), x = (ln I(Z-eps) - ln I(Z+eps))/2.
- I = 1 + b cos(Az - 270 deg) (west brighter): pointing the "N" and "S" arms delta clockwise of true gives
  N = 1 - b sin(delta), S = 1 + b sin(delta), so A_NS = b sin(delta). First harmonic: exact for trigonometric interpolation.
- Pressure wave p(t) = a cos(2 pi (t - t0)/P): equal alternating blocks of length T. For 2T = P the two arms' means differ by
  4a/pi at the worst phase; whole days with T = 1 h give 0 for P = 12 h and 24 h (each arm samples the wave uniformly).
"""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

_spec = importlib.util.spec_from_file_location(
    "measurement_systematics", Path(__file__).resolve().parents[1] / "scripts" / "measurement_systematics.py")
ms = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ms)

Z = np.array([0.0, 15.0, 30.0, 45.0, 60.0])
AZ = np.arange(0.0, 360.0, 45.0)


def _map(f):
    return ms.DirectionMap(Z, AZ, np.array([[f(z, a) for a in AZ] for z in Z]))


def test_map_reproduces_nodes():
    f = lambda z, a: math.cos(math.radians(z)) ** 2 * (1 + 0.1 * math.sin(math.radians(a)) + 0.02 * math.cos(math.radians(2 * a)))
    m = _map(f)
    for z in Z[1:]:
        for a in AZ:
            assert m(z, a) == pytest.approx(f(z, a), rel=1e-12)


def test_zenith_slope_of_cos_n_map():
    m = _map(lambda z, a: math.cos(math.radians(z)) ** 2.1)
    below, above = m.zenith_slope_per_deg(45.0, 0.0)
    exact = -2.1 * math.tan(math.radians(45.0)) * math.pi / 180.0
    assert below == pytest.approx(exact, rel=1e-9) and above == pytest.approx(exact, rel=1e-9)


def test_zenith_slope_last_row_has_no_upper_side():
    m = _map(lambda z, a: math.cos(math.radians(z)) ** 2)
    below, above = m.zenith_slope_per_deg(60.0, 0.0)
    assert below == pytest.approx(-2 * math.tan(math.radians(60.0)) * math.pi / 180.0, rel=1e-9) and math.isnan(above)


def test_asymmetry_signs_at_nodes():
    south = _map(lambda z, a: 1.0 - 0.1 * math.cos(math.radians(a)))
    west = _map(lambda z, a: 1.0 - 0.1 * math.sin(math.radians(a)))
    assert ms.asymmetry(south, 45.0, "NS") == pytest.approx(0.1, rel=1e-12)
    assert ms.asymmetry(west, 45.0, "EW") == pytest.approx(0.1, rel=1e-12)
    assert ms.asymmetry(south, 45.0, "EW") == pytest.approx(0.0, abs=1e-12)


def test_floor_tilt_closed_form():
    n, eps = 2.0, 0.25
    m = _map(lambda z, a: math.cos(math.radians(z)) ** n)
    lnI = lambda z: n * math.log(math.cos(math.radians(z)))
    expected = math.tanh((lnI(45.0 - eps) - lnI(45.0 + eps)) / 2)
    assert ms.shift_from_floor_tilt(m, 45.0, "NS", eps) == pytest.approx(expected, rel=1e-9)
    assert ms.shift_from_floor_tilt(m, 45.0, "NS", -eps) == pytest.approx(-expected, rel=1e-9)


def test_azimuth_error_leaks_east_west_into_north_south():
    b, delta = 0.065, 5.0
    m = _map(lambda z, a: 1.0 - b * math.sin(math.radians(a)))   # west brighter
    assert ms.shift_from_azimuth_error(m, 45.0, "NS", delta) == pytest.approx(b * math.sin(math.radians(delta)), rel=1e-9)


def test_pressure_half_period_blocks_are_the_worst_case():
    waves = [(1.2, 12.0)]
    got = ms.worst_pressure_difference_hPa(waves, block_h=6.0, days=1)
    assert got == pytest.approx(4 * 1.2 / math.pi, rel=1e-4)


@pytest.mark.parametrize("waves", [[(1.2, 12.0)], [(0.7, 24.0)], [(1.2, 12.0), (0.7, 24.0)]])
def test_hourly_alternation_over_whole_days_cancels(waves):
    assert ms.worst_pressure_difference_hPa(waves, block_h=1.0, days=1) == pytest.approx(0.0, abs=1e-9)


def test_block_must_give_whole_number_of_pairs_per_campaign():
    with pytest.raises(ValueError):
        ms.worst_pressure_difference_hPa([(1.2, 12.0)], block_h=5.0, days=1)


def test_pressure_asymmetry_shift_is_half_beta_dp():
    assert ms.shift_from_pressure(-0.13, 1.5) == pytest.approx(0.5 * 0.0013 * 1.5, rel=1e-12)


def test_tolerance_inverts_linear_response():
    assert ms.tolerance_for(lambda e: 0.0361 * e, budget=0.001) == pytest.approx(0.001 / 0.0361, rel=1e-6)


# ---- Added 2026-12-08 after the audit (R1-G1, G3, G5, C1, C4, C5); tolerances fixed before running.
def test_tolerance_without_linear_term_uses_the_real_response():
    """A_NS = 0, west-bright map: an azimuth error moves A_EW by b (1 - cos delta), which has no linear term."""
    b = 0.065
    m = _map(lambda z, a: 1.0 - b * math.sin(math.radians(a)))
    got = ms.tolerance_for(lambda e: ms.shift_from_azimuth_error(m, 45.0, "EW", e), budget=0.001)
    assert got == pytest.approx(math.degrees(math.acos(1 - 0.001 / b)), rel=1e-6)


def test_tolerance_takes_the_worse_sign():
    assert ms.tolerance_for(lambda e: 0.01 * e if e > 0 else 0.02 * e, budget=0.001) == pytest.approx(0.05, rel=1e-6)


def test_tolerance_is_infinite_when_never_reached():
    assert ms.tolerance_for(lambda e: 0.0, budget=0.001) == math.inf


@pytest.mark.parametrize("n", [15, 35, 139])
def test_dispersion_interval_rejects_poisson_at_the_stated_rate(n):
    """var/mean of n Poisson blocks follows chi2(n-1)/(n-1): a 1 % two-sided interval rejects ~1 % (MC, 20 000 series)."""
    lo, hi = ms.dispersion_interval(n, alpha=0.01)
    x = np.random.default_rng(8).poisson(1000, (20_000, n))
    D = x.var(axis=1, ddof=1) / x.mean(axis=1)
    assert ((D < lo) | (D > hi)).mean() == pytest.approx(0.01, abs=0.004)


def test_declination_sign_and_site():
    """Same field components, angle recomputed here: east positive, degrees."""
    import datetime

    import ppigrf
    from cutoff.sites import load_site
    s = load_site("usfq_cumbaya")
    Be, Bn, _ = ppigrf.igrf(s.lon_deg, s.lat_deg, s.alt_m / 1000.0, datetime.datetime(2027, 1, 1))
    expected = math.degrees(math.atan(float(np.ravel(Be)[0]) / float(np.ravel(Bn)[0])))   # B_north > 0 here
    assert ms.declination_deg("usfq_cumbaya", 2027.0) == pytest.approx(expected, abs=1e-9)


def _write_run(d, model, f):
    import json
    d.mkdir(parents=True)
    with open(d / "directions.csv", "w") as fh:
        fh.write("zenith_deg,azimuth_deg,I_gt1,I_gt0p3\n0.0,0.0,1.0,2.0\n")
        for z in Z[1:]:
            for a in AZ:
                fh.write(f"{z},{a},{f(z, a)},{2 * f(z, a)}\n")
    (d / "manifest.json").write_text(json.dumps(
        {"physics": {"baseline": {}, "model": {"interaction_model": model[0], "primary": model[1]}}}))
    return d


def test_read_map_columns_vertical_row_and_incomplete_grid(tmp_path):
    f = lambda z, a: math.cos(math.radians(z)) ** 2 * (1 + 0.1 * math.sin(math.radians(a)))
    p = _write_run(tmp_path / "r", ("M", "P"), f) / "directions.csv"
    m = ms.read_map(p, "I_gt0p3")
    assert m(45.0, 90.0) == pytest.approx(2 * f(45.0, 90.0), rel=1e-12)
    assert np.all(m.I[0] == 2.0)
    p.write_text("\n".join(p.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(ValueError, match="incomplete"):
        ms.read_map(p, "I_gt1")


def test_main_writes_model_spread(tmp_path):
    import csv
    import json
    c = lambda z: math.cos(math.radians(z)) ** 2
    west = lambda b: (lambda z, a: c(z) * (1 - b * math.sin(math.radians(a)) - 0.02 * math.cos(math.radians(a))))
    runs = {}
    for name, model, b in (("i1", ("A", "X"), 0.05), ("d1", ("A", "X"), 0.07), ("i2", ("B", "X"), 0.06), ("d2", ("B", "X"), 0.08)):
        runs[name] = str(_write_run(tmp_path / name, model, west(b)))
    out = ms.main(["--flux-igrf", runs["i1"] + "/directions.csv", "--flux-dipole", runs["d1"] + "/directions.csv",
                   "--model", "A+X", runs["i1"], runs["d1"], "--model", "B+X", runs["i2"], runs["d2"],
                   "--blocks", "15", "--runs-dir", str(tmp_path / "out")])
    rows = list(csv.DictReader(open(out / "models.csv")))
    ew45 = [r for r in rows if r["pair"] == "EW" and float(r["zenith_deg"]) == 45.0]
    assert {r["model"]: round(float(r["A_igrf_pct"]), 9) for r in ew45} == {"A+X": 5.0, "B+X": 6.0}
    man = json.loads((out / "manifest.json").read_text())
    assert len(man["inputs_sha256"]) == 4 and man["physics"]["declination_deg"] < 0
    with pytest.raises(ValueError, match="label"):
        ms.main(["--flux-igrf", runs["i1"] + "/directions.csv", "--flux-dipole", runs["d1"] + "/directions.csv",
                 "--model", "wrong", runs["i1"], runs["d1"], "--runs-dir", str(tmp_path / "out2")])
