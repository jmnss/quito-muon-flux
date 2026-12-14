"""Numbers printed on the poster (docs/poster/poster.tex) against the run files they come from."""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fp", ROOT / "scripts" / "fig_poster.py")
fp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fp)


@pytest.fixture(autouse=True)
def _cwd(monkeypatch):
    monkeypatch.chdir(ROOT)


def test_cutoff_differences_at_60():
    igrf, dip = fp.fd.read_rc(fp.OTSO_IGRF), fp.fd.read_rc(fp.OTSO_DIP)
    assert f"{fp.ns(igrf, 60.0):+.1f} {fp.ns(dip, 60.0):+.1f} {fp.ns(fp.stormer_table(), 60.0):+.1f}" == "+7.4 +1.8 -0.2"
    assert round(fp.ns(igrf, 60.0), 1) - round(fp.ns(dip, 60.0), 1) == pytest.approx(5.6)


def test_our_tracer_agrees_with_otso_lines():
    """Markers (dR 0.05) and lines (dR 0.01): R_C within the 0.08 GV quoted on the poster, rounded to 2 decimals."""
    for a, b in ((fp.OURS_IGRF, fp.OTSO_IGRF), (fp.OURS_DIP, fp.OTSO_DIP)):
        A, B = fp.fd.read_rc(a), fp.fd.read_rc(b)
        assert max(round(abs(A[k] - B[k]), 2) for k in A if k in B) <= 0.08


def test_multipole_labels():
    assert [f"{v:.1f}" for _, v in fp.multipole_values()] == ["1.8", "1.7", "4.8", "6.8", "7.1", "7.4"]


def test_muon_ranges_gsf_and_h3a():
    t = fp.muon_tables()
    z = (30.0, 45.0, 60.0)
    g = [t[m][q] for m in t if "GSF" in m for q in z]
    h = [t[m][q] for m in t if "H3a" in m for q in z]
    assert (f"{min(a for a, _ in g):.1f}", f"{max(a for a, _ in g):.1f}") == ("2.2", "2.8")
    assert (f"{min(a / d for a, d in g):.1f}", f"{max(a / d for a, d in g):.1f}") == ("3.3", "3.7")
    assert f"{min(a for a, _ in h):.1f}" == "1.9"
    assert (f"{min(a - d for a, d in g):.1f}", f"{max(a - d for a, d in g):.1f}") == ("1.5", "2.1")
