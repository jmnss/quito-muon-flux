"""BESS reference tables (refs_pending/): loader, checksums and spot values read from the page images (fast)."""
import hashlib
from pathlib import Path

import pytest
import yaml

from flux.refdata import load_bess

ROOT = Path(__file__).resolve().parents[1]
GATE = yaml.safe_load((ROOT / "config/gate_phase3_bess.yaml").read_text())


@pytest.mark.parametrize("site", ["norikura", "tsukuba"])
def test_reference_file_checksum(site):
    ref = GATE["references"][site]
    digest = hashlib.sha256((ROOT / ref["file"]).read_bytes()).hexdigest()
    assert digest == ref["sha256"]


def test_norikura_table_spot_values():
    t = load_bess(ROOT / GATE["references"]["norikura"]["file"])
    assert len(t["p_lo"]) == 35
    # first row (x10 multiplier), multiplier change at 1.90-2.20, last row (x10^-3): Sanuki2002 v3 pp. 20-21
    assert (t["p_lo"][0], t["p_hi"][0]) == (0.576, 0.669)
    assert t["flux_mup"][0] == pytest.approx(23.9) and t["flux_mum"][0] == pytest.approx(22.9)
    assert t["flux_mup"][8] == pytest.approx(11.6) and t["flux_mum"][8] == pytest.approx(9.79)
    assert t["flux_mup"][-1] == pytest.approx(1.70e-3) and t["flux_mum"][-1] == pytest.approx(1.25e-3)
    assert t["flux_tot"][-1] == pytest.approx(2.95e-3)


def test_tsukuba_table_spot_values():
    t = load_bess(ROOT / GATE["references"]["tsukuba"]["file"])
    assert len(t["p_lo"]) == 48
    assert t["flux_mup"][0] == pytest.approx(13.86) and t["flux_mum"][0] == pytest.approx(12.45)
    assert (t["p_lo"][-1], t["p_hi"][-1]) == (19.077, 20.552)
    assert t["flux_mup"][-1] == pytest.approx(0.1227) and t["flux_mum"][-1] == pytest.approx(0.09271)


def test_total_error_is_quadrature_sum():
    t = load_bess(ROOT / GATE["references"]["norikura"]["file"])
    import numpy as np
    e = np.sqrt(t["stat_mup"] ** 2 + t["sys_mup"] ** 2 + t["stat_mum"] ** 2 + t["sys_mum"] ** 2)
    assert np.allclose(t["err_tot"], e)
