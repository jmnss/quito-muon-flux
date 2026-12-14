"""Smoke test of scripts/cutoff_points.py (coarse settings so it runs in seconds)."""
import csv
import json
import subprocess
import sys

import pytest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _run(tmp_path, *extra):
    cmd = [sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
           "--dR", "0.5", "--forbidden-run", "1.0", "--n-workers", "1", "--s-max", "50", *extra]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
    return Path(out.stdout.strip().splitlines()[-1])


def test_grid_mode_igrf12(tmp_path):
    grid = tmp_path / "grid.csv"
    grid.write_text("# test grid\nlat_deg,lon_E_deg,R_C_GV\n60,0,1.0\n")
    run = _run(tmp_path, "--grid", str(grid), "--coeffs", "refs/igrf12/igrf12coeffs.txt", "--epochs", "2015.0")
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert len(rows) == 1
    r = rows[0]
    assert r["point"] == "grid_60_0" and float(r["epoch_year"]) == 2015.0
    assert float(r["R_U_GV"]) >= float(r["R_C_GV"]) >= float(r["R_L_GV"]) > 0
    assert float(r["R_ref_GV"]) == 1.0 and r["delta_GV"] != ""
    assert (run / "scans" / "grid_60_0_2015.0.csv").exists()
    m = json.loads((run / "manifest.json").read_text())
    assert m["physics"]["field_model"].startswith("IGRF") and str(grid) in m["inputs_sha256"]


def test_site_mode(tmp_path):
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0")
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert rows[0]["point"] == "usfq_cumbaya" and rows[0]["R_ref_GV"] == ""
    assert float(rows[0]["R_S_GV"]) > 10


def test_max_step_option_is_used_and_recorded(tmp_path):
    """Review 2026-12-01: max_step (the step cap that dominates the discretisation) must be a parameter and the
    manifest must record the value actually used and the git state at the start of the run."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0", "--max-step", "0.1")
    m = json.loads((run / "manifest.json").read_text())
    assert m["config"]["max_step"] == 0.1
    assert "max_step=0.1 a" in m["physics"]["step_control"]
    assert "git_at_end" in m
    scan = list(csv.DictReader(open(run / "scans" / "usfq_cumbaya_2027.0.csv")))
    assert scan


def test_crash_altitude_is_its_own_option(tmp_path):
    """Deferred minor of the 2a review: the crash altitude was tied to --start-alt-km. It is now --crash-alt-km
    (default 20 km, the approved criterion), recorded in the manifest; above the start altitude it is refused."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0", "--crash-alt-km", "15")
    m = json.loads((run / "manifest.json").read_text())
    assert m["config"]["crash_alt_km"] == 15.0 and m["config"]["start_alt_km"] == 20.0
    assert "geodetic altitude < 15.0 km" in m["physics"]["forbidden_criterion"]
    cmd = [sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
           "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--crash-alt-km", "25"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert out.returncode != 0 and "crash-alt-km" in out.stderr


def test_directions_option(tmp_path):
    """2026-12-02: oblique arrivals (zenith/azimuth, azimuth clockwise from geographic north, direction the particle
    arrives from); one row per point x direction; vertical default unchanged."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0", "--start-factor", "3",
               "--directions", "30/90", "30/270")
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert [r["point"] for r in rows] == ["usfq_cumbaya_Z30_A90", "usfq_cumbaya_Z30_A270"]
    assert [(float(r["zenith_deg"]), float(r["azimuth_deg"])) for r in rows] == [(30.0, 90.0), (30.0, 270.0)]
    m = json.loads((run / "manifest.json").read_text())
    assert m["physics"]["directions_deg"] == [[30.0, 90.0], [30.0, 270.0]]
    assert (run / "scans" / "usfq_cumbaya_Z30_A90_2027.0.csv").exists()


def test_directions_reject_zero_zenith_with_azimuth(tmp_path):
    """Review 2026-12-02 (minor 3): "0/A" with A != 0 would be named like the vertical point and overwrite its scan;
    the vertical direction is only "0/0"."""
    cmd = [sys.executable, "scripts/cutoff_points.py", "--runs-dir", str(tmp_path), "--sites", "usfq_cumbaya",
           "--epochs", "2027.0", "--directions", "0/90"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert out.returncode != 0 and "0/0" in out.stderr


def test_start_margin_recorded_warned_and_strict(tmp_path):
    """Review 2026-12-02 (2b, important 1): the span of allowed rigidities from the start down to R_U is recorded
    (start_margin_GV = R_start - R_U); below --forbidden-run it is warned on stderr, and --strict-start-margin
    turns it into an error. Grid point at 60 N with dR 0.5: start 1.5 R_S is < 1 GV above R_U."""
    grid = tmp_path / "grid.csv"
    grid.write_text("lat_deg,lon_E_deg,R_C_GV\n60,0,1.0\n")
    base = [sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path), "--dR", "0.5",
            "--forbidden-run", "1.0", "--n-workers", "1", "--s-max", "50", "--grid", str(grid),
            "--coeffs", "refs/igrf12/igrf12coeffs.txt", "--epochs", "2015.0"]
    out = subprocess.run(base, cwd=ROOT, capture_output=True, text=True, check=True)
    r = list(csv.DictReader(open(Path(out.stdout.strip().splitlines()[-1]) / "cutoffs.csv")))[0]
    assert float(r["start_margin_GV"]) == float(r["R_start_GV"]) - float(r["R_U_GV"]) < 1.0
    assert "WARNING start margin" in out.stderr
    bad = subprocess.run(base + ["--strict-start-margin"], cwd=ROOT, capture_output=True, text=True)
    assert bad.returncode != 0 and "allowed margin" in bad.stderr


def test_vertical_default_has_zero_zenith(tmp_path):
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0")
    r = list(csv.DictReader(open(run / "cutoffs.csv")))[0]
    assert r["point"] == "usfq_cumbaya" and float(r["zenith_deg"]) == 0.0


def test_external_t89_option(tmp_path):
    """Phase 2c: --external T89 --kp ... --utc ... runs one scan per (Kp, UTC), names the points and records
    the external model, Kp, iopt, UTC and dipole tilt in cutoffs.csv and in the manifest. The default stays
    internal-only (no new rows, same field_model text)."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0", "--external", "T89",
               "--kp", "0", "6", "--utc", "2027-03-21T06:00", "2027-03-21T18:00")
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert [r["point"] for r in rows] == ["usfq_cumbaya_kp0_2027-03-21T0600", "usfq_cumbaya_kp0_2027-03-21T1800",
                                          "usfq_cumbaya_kp6_2027-03-21T0600", "usfq_cumbaya_kp6_2027-03-21T1800"]
    assert [r["iopt"] for r in rows] == ["1", "1", "7", "7"]
    assert all(r["external"] == "T89c" and r["tilt_deg"] != "" for r in rows)
    m = json.loads((run / "manifest.json").read_text())
    assert "T89c" in m["physics"]["field_model"]
    assert m["config"]["kp"] == [0.0, 6.0]
    plain = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "2.0")
    r0 = list(csv.DictReader(open(plain / "cutoffs.csv")))
    assert len(r0) == 1 and r0[0]["external"] == "none" and r0[0]["kp"] == ""


def test_start_radius_option(tmp_path):
    """Phase 2c published gate (SmartShea1999, 450 km): --start-radius-km starts at that geocentric radius along
    the radial direction (latitude taken as geocentric) instead of a geodetic altitude along the ellipsoid normal."""
    grid = tmp_path / "grid.csv"
    grid.write_text("lat_deg,lon_E_deg\n0,270\n")
    run = _run(tmp_path, "--grid", str(grid), "--epochs", "1995.0", "--dR", "2.0", "--start-radius-km", "6821.2")
    m = json.loads((run / "manifest.json").read_text())
    assert m["config"]["start_radius_km"] == 6821.2
    assert "6821.2 km geocentric" in m["physics"]["start"]
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert 8.0 < float(rows[0]["R_S_GV"]) < 16.0


def test_internal_dipole_option(tmp_path):
    """--internal dipole traces in the epoch's centred dipole (IGRF truncated at degree 1, cutoff.field.DipoleField)
    with the same method (solid Earth, 20 km crash surface). Reference: OTSO with the same degree-1 coefficients,
    vertical at USFQ, 2027.0: R_C = 13.75 GV (runs/20261203-2224_otso-directional-usfq_c7ae116/compare.csv, dR 0.01).
    Tolerance 0.5 GV = the coarse rigidity step of this smoke test (fixed before running). The default stays IGRF."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "0.5", "--internal", "dipole")
    r = list(csv.DictReader(open(run / "cutoffs.csv")))[0]
    assert abs(float(r["R_C_GV"]) - 13.75) <= 0.5
    m = json.loads((run / "manifest.json").read_text())
    assert "centred dipole" in m["physics"]["field_model"] and m["config"]["internal"] == "dipole"
    bad = subprocess.run([sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
                          "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--internal", "dipole", "--external", "T89",
                          "--kp", "0", "--utc", "2027-03-21T06:00"], cwd=ROOT, capture_output=True, text=True)
    assert bad.returncode != 0 and "--internal dipole" in bad.stderr


@pytest.mark.slow
def test_earth_none_option_for_dipole(tmp_path):
    """--earth none (dipole only): no solid Earth, as in the approved phase-2a criterion. Reference: Störmer formula
    at the start point (R_S, computed by the script itself); tolerance 0.5 GV = the coarse dR (fixed before running).
    First version (2026-12-04) inherited the smoke helper's --s-max 50: without the Earth, near-cutoff orbits do not
    escape in 50 a and the cutoff came out 0.6 GV high (LOG.md). Configuration corrected to the approved s_max = 1000 a;
    reference and tolerance unchanged."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "0.5", "--internal", "dipole",
               "--earth", "none", "--s-max", "1000")
    r = list(csv.DictReader(open(run / "cutoffs.csv")))[0]
    assert abs(float(r["R_C_GV"]) - float(r["R_S_GV"])) <= 0.5
    m = json.loads((run / "manifest.json").read_text())
    assert m["config"]["earth"] == "none" and "no solid Earth" in m["physics"]["forbidden_criterion"]
    bad = subprocess.run([sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
                          "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--earth", "none"],
                         cwd=ROOT, capture_output=True, text=True)
    assert bad.returncode != 0 and "--earth none" in bad.stderr


def test_forbidden_run_default_is_production_value(tmp_path):
    """External audit 2026-12-07 (CR-2): without --forbidden-run the scripts use cutoff.scan.FORBIDDEN_RUN_GV."""
    from cutoff.scan import FORBIDDEN_RUN_GV
    cmd = [sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path), "--dR", "2.0",
           "--n-workers", "1", "--s-max", "50", "--sites", "usfq_cumbaya", "--epochs", "2027.0"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
    m = json.loads((Path(out.stdout.strip().splitlines()[-1]) / "manifest.json").read_text())
    assert m["config"]["forbidden_run"] == FORBIDDEN_RUN_GV


def test_R_S_column_is_directional(tmp_path):
    """External audit 2026-12-07 (ME-1): for Z > 0 the column R_S_GV held the VERTICAL Störmer cutoff. It must be the
    Störmer value of the row's direction; the scan start stays tied to the vertical value (3.5 x 13.40 GV, snapped up to
    the 10 GV grid of this test). Reference: R_Stormer_GV at (60, 90) in
    runs/20261204-0257_compare-directional-usfq_48e0708/field_vs_method.csv (feasibility_ew.stormer_rows)."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "10", "--start-factor", "3.5",
               "--directions", "60/90")
    (r,) = csv.DictReader(open(run / "cutoffs.csv"))
    assert float(r["R_S_GV"]) == pytest.approx(27.110643491559237, rel=1e-9)
    assert float(r["R_start_GV"]) == pytest.approx(50.0)


def test_read_grid_latitude_filter():
    """External audit 2026-12-07 (IM-6): the 2b gate ran on hand-filtered copies of the Table 1A file in tmp/. The filter is
    now an option (--grid-lats), so the run reads, and hashes, the reference file itself."""
    sys.path.insert(0, str(ROOT / "scripts"))
    from cutoff_points import read_grid
    ref = ROOT / "refs_pending" / "smartshea2019_table1a_subset.csv"
    assert len(read_grid(ref)) == 60
    eq, mid = read_grid(ref, lats=[5, 0, -5]), read_grid(ref, lats=[50, 45])
    assert len(eq) == 36 and {p[1] for p in eq} == {5.0, 0.0, -5.0}
    assert len(mid) == 24 and {p[1] for p in mid} == {50.0, 45.0}
    with pytest.raises(ValueError, match="10"):
        read_grid(ref, lats=[5, 10])


def test_grid_lats_option(tmp_path):
    grid = tmp_path / "grid.csv"
    grid.write_text("lat_deg,lon_E_deg,R_C_GV\n60,0,1.0\n0,285,12.0\n")
    run = _run(tmp_path, "--grid", str(grid), "--grid-lats", "60", "--coeffs", "refs/igrf12/igrf12coeffs.txt",
               "--epochs", "2015.0")
    rows = list(csv.DictReader(open(run / "cutoffs.csv")))
    assert [r["point"] for r in rows] == ["grid_60_0"]
    m = json.loads((run / "manifest.json").read_text())
    assert m["config"]["grid_lats"] == [60.0] and str(grid) in m["inputs_sha256"]


def _cutoff_values(run):
    return [(r["point"], r["R_U_GV"], r["R_L_GV"], r["R_C_GV"]) for r in csv.DictReader(open(run / "cutoffs.csv"))]


def test_max_degree_option_truncates_the_traced_field(tmp_path):
    """--max-degree N traces in IGRF truncated at degree N. At USFQ (60, 180) the dipole and the full field differ by 4 GV
    (16.25 vs 12.0 GV, runs/20261204-0211 and 20261202-0909), so with dR = 1 GV: N = 1 must give the cutoffs of --internal
    dipole, N = 13 those of the default, and the two must differ."""
    base = ["--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "1.0", "--start-factor", "2.0", "--directions",
            "60/180"]
    default = _run(tmp_path, *base, "--topic", "default")
    n13 = _run(tmp_path, *base, "--max-degree", "13", "--topic", "n13")
    n1 = _run(tmp_path, *base, "--max-degree", "1", "--topic", "n1")
    dip = _run(tmp_path, *base, "--internal", "dipole", "--topic", "dip")
    assert _cutoff_values(n13) == _cutoff_values(default)
    assert _cutoff_values(n1) == _cutoff_values(dip)
    assert _cutoff_values(n1) != _cutoff_values(n13)
    phys = {k: json.loads((r / "manifest.json").read_text())["physics"]
            for k, r in (("default", default), ("n1", n1), ("dip", dip))}
    assert phys["default"]["max_degree"] == 13 and phys["n1"]["max_degree"] == 1 and phys["dip"]["max_degree"] == 1
    assert phys["default"]["field_model"] == "IGRF (IGRF14.shc), internal field only"          # unchanged text
    assert "truncated at degree 1" in phys["n1"]["field_model"]


@pytest.mark.parametrize("extra, message", [
    (["--internal", "dipole", "--max-degree", "1"], "--max-degree cannot be combined with --internal dipole"),
    (["--internal", "dipole", "--max-degree", "13"], "--max-degree cannot be combined with --internal dipole"),
    (["--max-degree", "0"], "--max-degree must be between 1 and 13"),
    (["--max-degree", "14"], "--max-degree must be between 1 and 13"),
    (["--max-degree", "2", "--external", "T89", "--kp", "0", "--utc", "2027-03-21T06:00"],
     "--max-degree is only supported without an external field"),
])
def test_max_degree_invalid_combinations(tmp_path, extra, message):
    """Refused: with --internal dipole (degree 1 by definition), outside 1..13 (IGRFField would clamp in silence and the
    manifest would lie), and with an external field (not validated)."""
    out = subprocess.run([sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
                          "--sites", "usfq_cumbaya", "--epochs", "2027.0", *extra], cwd=ROOT, capture_output=True,
                         text=True)
    assert out.returncode == 2 and message in out.stderr.splitlines()[-1]
    assert not list(tmp_path.iterdir())


def test_internal_eccentric_option(tmp_path):
    """--internal eccentric traces in the epoch's Schmidt eccentric dipole (cutoff.field.EccentricDipoleField, validated
    in tests/test_eccentric_dipole.py). Smoke test only: no published directional value exists for it."""
    run = _run(tmp_path, "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--dR", "0.5", "--internal", "eccentric")
    r = list(csv.DictReader(open(run / "cutoffs.csv")))[0]
    assert 5.0 < float(r["R_C_GV"]) < 25.0
    m = json.loads((run / "manifest.json").read_text())
    assert "eccentric dipole" in m["physics"]["field_model"] and m["physics"]["max_degree"] == 2
    assert len(m["physics"]["eccentric_offset_km"]) == 3
    # audit 2026-12-09 (R1-C3): max_degree = 2 counts the Gauss coefficients used; the traced field is a degree-1 dipole
    assert m["physics"]["traced_field_degree"] == 1 and m["physics"]["gauss_coefficients_max_degree"] == 2
    for extra in (["--max-degree", "3"], ["--earth", "none"]):
        bad = subprocess.run([sys.executable, str(ROOT / "scripts" / "cutoff_points.py"), "--runs-dir", str(tmp_path),
                              "--sites", "usfq_cumbaya", "--epochs", "2027.0", "--internal", "eccentric", *extra],
                             cwd=ROOT, capture_output=True, text=True)
        assert bad.returncode != 0
