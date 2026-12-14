import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("fig_phase3", ROOT / "scripts" / "fig_phase3.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _secular_csv(tmp_path, sites):
    lines = ["site,epoch_year,R_C_GV,I_gt1_over_ref,ref_epoch"]
    for s in sites:
        lines += [f"{s},1950.0,13.3,0.98,2025.0", f"{s},2025.0,12.4,1.0,2025.0"]
    (tmp_path / "secular.csv").write_text("\n".join(lines) + "\n")
    return tmp_path


def test_fig_secular_three_sites(tmp_path):
    m = _mod()
    fig = m.fig_secular(_secular_csv(tmp_path, ["usfq_cumbaya", "huancayo", "chacaltaya"]))
    m.plt.close(fig)


def test_fig_secular_rejects_more_sites_than_palette(tmp_path):
    with pytest.raises(ValueError, match="at most 3 sites"):
        _mod().fig_secular(_secular_csv(tmp_path, ["quito_lago", "tulcan", "riobamba", "cuenca"]))


def test_fig_solar_rejects_more_sites_than_palette(tmp_path):
    lines = ["site,year,month,phi_MV,I_gt1_over_SC24avg"] + [f"s{i},2010,1,400,1.0" for i in range(4)]
    (tmp_path / "solar.csv").write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="at most 3 sites"):
        _mod().fig_solar(tmp_path)
