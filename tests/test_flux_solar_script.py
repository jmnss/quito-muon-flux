import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("flux_solar", ROOT / "scripts" / "flux_solar.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_months_inclusive_across_year_end():
    assert _mod().months("2008-11", "2009-02") == [(2008, 11), (2008, 12), (2009, 1), (2009, 2)]
    assert len(_mod().months("2008-12", "2025-12")) == 17 * 12 + 1
