"""Smoke test of scripts/fig_truncation.py (synthetic rows)."""
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location("fig_truncation",
                                               Path(__file__).resolve().parents[1] / "scripts" / "fig_truncation.py")
ft = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ft)


def test_fractions_and_figure():
    rows = [{"degree": str(n), "zenith_deg": str(z), "ns_fraction": str(f)}
            for z in (30.0, 45.0, 60.0) for n, f in ((1, 0.0), (2, 0.5), (13, 1.0))]
    assert ft.fractions(rows, 60.0) == [(1, 0.0), (2, 50.0), (13, 100.0)]
    assert ft.fig_truncation(rows) is not None
