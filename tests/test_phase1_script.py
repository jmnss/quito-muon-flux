"""Smoke test for scripts/phase1_stormer_site.py (Störmer at a site, per epoch)."""
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from cutoff.stormer import stormer_vertical_GV

REPO = Path(__file__).resolve().parents[1]
COLUMNS = ["site", "epoch_year", "g10_nT", "g11_nT", "h11_nT", "M_GV", "lat_m_deg", "r_a", "R_S_vertical_GV"]


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    runs = tmp_path_factory.mktemp("runs")
    subprocess.run([sys.executable, str(REPO / "scripts/phase1_stormer_site.py"), "--site", "usfq_cumbaya",
                    "--epochs", "2025.0", "2027.0", "--runs-dir", str(runs)], check=True, cwd=REPO)
    (d,) = list(runs.iterdir())
    return d


def test_csv_and_manifest_written(run_dir):
    rows = list(csv.DictReader(open(run_dir / "stormer_site.csv")))
    assert [r["epoch_year"] for r in rows] == ["2025.0", "2027.0"]
    assert set(COLUMNS) <= rows[0].keys()
    m = json.loads((run_dir / "manifest.json").read_text())
    assert m["physics"]["field_model"].startswith("IGRF-14") and m["physics"]["site"] == "usfq_cumbaya"
    assert m["outputs"] == ["stormer_site.csv"]


def test_csv_values_consistent(run_dir):
    for r in csv.DictReader(open(run_dir / "stormer_site.csv")):
        R = stormer_vertical_GV(float(r["lat_m_deg"]), float(r["r_a"]), float(r["M_GV"]))
        assert float(r["R_S_vertical_GV"]) == pytest.approx(R, rel=1e-12)
        # start point 20 km above a site at ~2.3 km near the equator: r slightly above 1 a
        assert 1.0 < float(r["r_a"]) < 1.01 and np.isfinite(float(r["g10_nT"]))


def test_manifest_hashes_inputs(run_dir):     # site coordinates and IGRF coefficient file determine the result
    m = json.loads((run_dir / "manifest.json").read_text())
    keys = list(m["inputs_sha256"])
    assert any(k.endswith("config/sites.yaml") for k in keys)
    assert any(k.endswith("IGRF14.shc") for k in keys)
    assert m["physics"]["site_source"].startswith("Raspberry Shake")
