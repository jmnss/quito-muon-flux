import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("flux_secular", ROOT / "scripts" / "flux_secular.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_read_cutoffs_by_site_epoch(tmp_path):
    p = tmp_path / "cutoffs.csv"
    p.write_text("point,lat_deg,lon_deg,epoch_year,R_C_GV\nusfq_cumbaya,0,0,1950.0,13.1\nusfq_cumbaya,0,0,2025.0,12.4\n"
                 "chacaltaya,0,0,1950.0,12.0\n")
    rc = _mod().read_cutoffs_by_site_epoch(p)
    assert rc == {("usfq_cumbaya", 1950.0): 13.1, ("usfq_cumbaya", 2025.0): 12.4, ("chacaltaya", 1950.0): 12.0}
