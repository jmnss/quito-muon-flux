"""Smoke test of scripts/convergence.py with coarse levels (runs in seconds)."""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_convergence_dipole_coarse(tmp_path):
    cmd = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path), "--dipole-lats", "0",
           "--dR-levels", "2.0", "1.0", "0.5", "--rtol-levels", "1e-6", "1e-7", "1e-8",
           "--smax-levels", "30", "60", "120", "--forbidden-run", "1.0", "--n-workers", "1"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
    run = Path(out.stdout.strip().splitlines()[-1])
    rows = list(csv.DictReader(open(run / "convergence.csv")))
    # 3 parameters x 3 levels, sharing the baseline (middle level of the other two parameters): 7 distinct scans
    assert {r["parameter"] for r in rows} == {"dR_GV", "rtol", "s_max_a"} and len(rows) == 9
    for r in rows:
        assert float(r["R_U_GV"]) >= float(r["R_C_GV"]) >= float(r["R_L_GV"])
    assert (run / "convergence.md").exists() and (run / "manifest.json").exists()


def test_convergence_max_step_levels(tmp_path):
    """Review 2026-12-01: optional 4th parameter max_step_a (3 levels); default runs keep the 3 parameters."""
    cmd = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path), "--dipole-lats", "0",
           "--dR-levels", "2.0", "1.0", "0.5", "--rtol-levels", "1e-6", "1e-7", "1e-8",
           "--smax-levels", "30", "60", "120", "--maxstep-levels", "0.2", "0.1", "0.05",
           "--forbidden-run", "1.0", "--n-workers", "1"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
    run = Path(out.stdout.strip().splitlines()[-1])
    rows = list(csv.DictReader(open(run / "convergence.csv")))
    assert {r["parameter"] for r in rows} == {"dR_GV", "rtol", "s_max_a", "max_step_a"} and len(rows) == 12
    assert {float(r["max_step_a"]) for r in rows if r["parameter"] == "max_step_a"} == {0.2, 0.1, 0.05}
    m = __import__("json").loads((run / "manifest.json").read_text())
    assert m["physics"]["step_control"]["max_step_a"] == [0.2, 0.1, 0.05] and "git_at_end" in m


def test_convergence_dipole_without_solid_earth(tmp_path):
    """2026-12-01 (afternoon): the approved phase-2a criterion is the dipole without solid Earth (earth="none");
    --no-solid-earth applies it to the dipole points, and the manifest records the Earth model of every point."""
    base = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path), "--dipole-lats", "0",
            "--dR-levels", "2.0", "1.0", "0.5", "--rtol-levels", "1e-6", "1e-7", "1e-8",
            "--smax-levels", "30", "60", "120", "--forbidden-run", "1.0", "--n-workers", "1"]
    for extra, expected in (([], "sphere"), (["--no-solid-earth"], "none")):
        out = subprocess.run(base + extra, cwd=ROOT, capture_output=True, text=True, check=True)
        run = Path(out.stdout.strip().splitlines()[-1])
        m = __import__("json").loads((run / "manifest.json").read_text())
        assert m["physics"]["earth_model"] == {"dipole_lat0": expected}
        for r in csv.DictReader(open(run / "convergence.csv")):
            assert float(r["R_U_GV"]) >= float(r["R_C_GV"]) >= float(r["R_L_GV"])


def test_no_solid_earth_rejected_for_sites(tmp_path):
    cmd = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path),
           "--sites", "usfq_cumbaya", "--no-solid-earth"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert out.returncode != 0 and "dipole" in out.stderr


def test_manifest_criteria_from_tracer_defaults(tmp_path):
    """Deferred minor of the 2a review: the trajectory criteria in the manifest come from cutoff.tracer.trace
    defaults (not hand-written text), and no observed order is reported for s_max (not a discretisation step)."""
    import inspect
    from cutoff.tracer import trace
    d = {k: v.default for k, v in inspect.signature(trace).parameters.items()}
    cmd = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path), "--dipole-lats", "0",
           "--dR-levels", "2.0", "1.0", "0.5", "--rtol-levels", "1e-6", "1e-7", "1e-8",
           "--smax-levels", "30", "60", "120", "--forbidden-run", "1.0", "--n-workers", "1"]
    run = Path(subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip().splitlines()[-1])
    phys = __import__("json").loads((run / "manifest.json").read_text())["physics"]
    assert phys["r_escape_a"] == d["r_escape_a"] and phys["crash_alt_km"] == d["crash_alt_km"]
    md = (run / "convergence.md").read_text()
    s_max_section = md.split("— s_max_a")[1].split("## ")[0]
    assert "not applicable" in s_max_section


def test_convergence_records_and_warns_start_margin(tmp_path):
    """2026-12-02 (pending item of the tracer review): convergence.py starts at 1.5 R_S; it records the start margin
    R_start - R_U per row and warns on stderr when it is below --forbidden-run (same rule as cutoff_points.py)."""
    cmd = [sys.executable, str(ROOT / "scripts" / "convergence.py"), "--runs-dir", str(tmp_path), "--dipole-lats", "0",
           "--dR-levels", "2.0", "1.0", "0.5", "--rtol-levels", "1e-6", "1e-7", "1e-8",
           "--smax-levels", "30", "60", "120", "--forbidden-run", "10.0", "--n-workers", "1"]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
    run = Path(out.stdout.strip().splitlines()[-1])
    rows = list(csv.DictReader(open(run / "convergence.csv")))
    for r in rows:
        assert abs(float(r["start_margin_GV"]) - (1.5 * float(r["R_S_GV"]) - float(r["R_U_GV"]))) < 1e-9
    assert all(float(r["start_margin_GV"]) < 10.0 for r in rows)
    assert "WARNING start margin" in out.stderr
