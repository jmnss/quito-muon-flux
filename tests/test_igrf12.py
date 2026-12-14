"""Reader for the official igrfNNcoeffs.txt format (phase 2b, IGRF-12 at refs/igrf12/).

Validation: definitive DGRF coefficients are frozen across generations, so the DGRF 2000, 2005 and 2010
columns of IGRF-12 must equal those of IGRF-14 (ppigrf's IGRF14.shc) exactly, for every (n, m).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from ppigrf.ppigrf import read_shc

from cutoff.field import IGRFField, read_igrf_coeffs_txt

IGRF12 = Path(__file__).resolve().parents[1] / "refs" / "igrf12" / "igrf12coeffs.txt"


@pytest.fixture(scope="module")
def gh12():
    return read_igrf_coeffs_txt(IGRF12)


def test_structure_like_read_shc(gh12):
    g, h = gh12
    g14, _ = read_shc()
    assert isinstance(g.index, pd.DatetimeIndex)
    assert g.index[0] == pd.Timestamp("1900-01-01") and g.index[-1] == pd.Timestamp("2020-01-01")
    assert set(g.columns) == set(g14.columns)        # (n, m) for n = 1..13 (h has m = 0 columns = 0)


@pytest.mark.parametrize("year", [2000, 2005, 2010])
def test_dgrf_equal_to_igrf14(gh12, year):
    g, h = gh12
    g14, h14 = read_shc()
    t = pd.Timestamp(f"{year}-01-01")
    for col in g14.columns:
        assert g.loc[t, col] == pytest.approx(g14.loc[t, col], abs=1e-9), col
        assert h.loc[t, col] == pytest.approx(h14.loc[t, col], abs=1e-9), col


def test_sv_node_2020(gh12):
    """2020 node = 2015 + 5 yr · SV; header line 'g 1 0 ... -29442.0 10.3' → −29442.0 + 51.5."""
    g, _ = gh12
    assert g.loc[pd.Timestamp("2020-01-01"), (1, 0)] == pytest.approx(-29442.0 + 5 * 10.3, abs=1e-9)
    assert g.loc[pd.Timestamp("2020-01-01"), (13, 13)] == pytest.approx(g.loc[pd.Timestamp("2015-01-01"), (13, 13)])


def test_igrffield_with_igrf12_2015():
    f = IGRFField(2015.0, shc_path=str(IGRF12))
    assert f.g10_g11_h11_nT[0] == pytest.approx(-29442.0, abs=1e-9)   # IGRF-12 2015 (not DGRF 2015 of IGRF-14)


def test_igrffield_igrf12_out_of_range():
    with pytest.raises(ValueError):
        IGRFField(2020.5, shc_path=str(IGRF12))


def _parse_column_raw(path, header_year):
    """Independent parse of igrfNNcoeffs.txt: {(kind, n, m): value} for the column whose header is header_year."""
    lines = Path(path).read_text().splitlines()
    head = next(line for line in lines if line.startswith("g/h")).split()
    col = head.index(header_year)
    out = {}
    for line in lines:
        p = line.split()
        if p and p[0] in ("g", "h"):
            out[(p[0], int(p[1]), int(p[2]))] = float(p[col])
    return out


def test_all_2015_coefficients_match_file(gh12):
    """Deferred minor of the 2a review: every (n, m) of the 2015 column (the epoch of phase 2b), not only g10."""
    g, h = gh12
    raw = _parse_column_raw(IGRF12, "2015.0")
    t = pd.Timestamp("2015-01-01")
    assert len(raw) == 195                       # n = 1..13: sum(2n + 1) = 195 Gauss coefficients
    for (kind, n, m), v in raw.items():
        table = g if kind == "g" else h
        assert table.loc[t, (n, m)] == pytest.approx(v, abs=1e-9), (kind, n, m)


def test_igrffield_igrf12_2015_degree1():
    raw = _parse_column_raw(IGRF12, "2015.0")
    f = IGRFField(2015.0, shc_path=str(IGRF12))
    assert f.g10_g11_h11_nT == pytest.approx((raw[("g", 1, 0)], raw[("g", 1, 1)], raw[("h", 1, 1)]), abs=1e-9)


@pytest.mark.parametrize("epoch", [2005.0, 2010.0])
def test_B_T_from_txt_coefficients_matches_ppigrf(epoch):
    """The field evaluated from igrfNNcoeffs.txt (external audit 2026-12-07, mutation M08: no test called B_T here).
    Reference: ppigrf.igrf_gc (independent evaluator, IGRF-14) at DGRF epochs, whose coefficients are frozen across
    generations (test_dgrf_equal_to_igrf14). Tolerance 1e-6 relative, the one of tests/test_field.py."""
    from test_field import _ppigrf_cart, _random_points
    f = IGRFField(epoch, shc_path=str(IGRF12))
    for x in _random_points(20, seed=2) + [x / np.linalg.norm(x) for x in _random_points(20, seed=3)]:
        ref = _ppigrf_cart(x, epoch)
        assert np.linalg.norm(f.B_T(x) - ref) <= 1e-6 * np.linalg.norm(ref)
