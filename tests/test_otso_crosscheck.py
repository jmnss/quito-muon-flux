"""Pure helpers of scripts/otso_crosscheck.py (OTSO itself runs only in .venv-otso and is not imported here)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from otso_crosscheck import custom_gauss_lists, lon_pm180  # noqa: E402

from cutoff.field import IGRFField  # noqa: E402


def test_custom_gauss_order_matches_otso_convention():
    """OTSO "Custom Gauss" expects g(0,0), g(1,0), g(1,1), g(2,0), ... (OTSO/_core/utils/igrf_utils.py,
    create_custom_coefficient_arrays docstring), i.e. index n(n+1)/2 + m."""
    f = IGRFField(2025.0)
    g, h, N = custom_gauss_lists(2025.0, None)
    assert N == 13
    assert len(g) == len(h) == (N + 1) * (N + 2) // 2
    idx = lambda n, m: n * (n + 1) // 2 + m  # noqa: E731
    assert g[idx(0, 0)] == 0.0 and h[idx(0, 0)] == 0.0
    for n, m in [(1, 0), (1, 1), (2, 1), (5, 3), (13, 13)]:
        assert g[idx(n, m)] == f._g[n][m]
        assert h[idx(n, m)] == f._h[n][m]
    assert all(h[idx(n, 0)] == 0.0 for n in range(N + 1))
    g10, g11, h11 = f.g10_g11_h11_nT   # property
    assert (g[1], g[2], h[2]) == (g10, g11, h11)


@pytest.mark.parametrize("lon_in, lon_out", [(270.0, -90.0), (285.0, -75.0), (300.0, -60.0), (180.0, 180.0),
                                             (-78.43, -78.43), (0.0, 0.0), (98.49, 98.49)])
def test_lon_pm180(lon_in, lon_out):
    assert lon_pm180(lon_in) == pytest.approx(lon_out, abs=1e-12)
