"""Inputs for the site flux run (fast)."""
from pathlib import Path

import numpy as np
import pytest

from flux.inputs import gsf_phi_table, phi_extreme_months, read_site_cutoffs

ROOT = Path(__file__).resolve().parents[1]
SITES_RUN = ROOT / "runs/20261201-0131_sites-igrf14_0cbbaec/cutoffs.csv"


def test_read_site_cutoffs_2027():
    rc = read_site_cutoffs(SITES_RUN, 2027.0)
    assert rc["usfq_cumbaya"] == pytest.approx(12.35)
    assert rc["chacaltaya"] == pytest.approx(11.44)
    assert len(rc) == 8


def test_read_site_cutoffs_missing_epoch():
    with pytest.raises(ValueError):
        read_site_cutoffs(SITES_RUN, 2030.0)


def test_phi_table_and_extremes():
    tab = gsf_phi_table("2026.1")
    assert tab[2025][0] == pytest.approx(953.9) and tab[1975][0] == pytest.approx(658.8)
    (ymin, mmin, phimin), (ymax, mmax, phimax) = phi_extreme_months(tab, 2015, 2025)
    vals = np.array([v for y in range(2015, 2026) for v in tab[y] if np.isfinite(v)])
    assert phimin == pytest.approx(vals.min()) and phimax == pytest.approx(vals.max())
    assert tab[ymin][mmin - 1] == pytest.approx(phimin) and tab[ymax][mmax - 1] == pytest.approx(phimax)


def test_read_direction_cutoffs(tmp_path):
    from flux.inputs import read_direction_cutoffs
    f = tmp_path / "cutoffs.csv"
    f.write_text("point,epoch_year,R_C_GV,zenith_deg,azimuth_deg\n"
                 "usfq_cumbaya,2027.0,12.35,0.0,0.0\n"
                 "usfq_cumbaya_Z30_A90,2027.0,15.5,30.0,90.0\n"
                 "usfq_cumbaya_Z30_A270,2027.0,10.1,30.0,270.0\n"
                 "loja_Z30_A90,2027.0,15.0,30.0,90.0\n")
    d = read_direction_cutoffs(f, "usfq_cumbaya", 2027.0)
    assert d == {(0.0, 0.0): 12.35, (30.0, 90.0): 15.5, (30.0, 270.0): 10.1}
