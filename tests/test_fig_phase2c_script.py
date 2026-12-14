import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("fig_phase2c", ROOT / "scripts" / "fig_phase2c.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_fig_kp_and_scales_build(tmp_path):
    p = tmp_path / "storm.csv"
    lines = ["site,epoch_year,kp,utc,tilt_deg,R_C_GV,R_C_internal_only_GV,dR_C_vs_internal_only_GV,I_gt1,I_gt1_over_internal_only,"
             "I_gt0p3,I_gt0p3_over_internal_only"]
    for kp, rc in ((0.0, 12.30), (6.0, 12.10)):
        for h in ("00", "06"):
            lines.append(f"usfq_cumbaya,2027.0,{kp},2027-03-21T{h}:00:00,1.0,{rc},12.35,{rc - 12.35},85,"
                         f"{1 + (12.35 - rc) * 0.01},116,1.0")
    p.write_text("\n".join(lines) + "\n")
    m = _mod()
    fig = m.fig_kp(p, "usfq_cumbaya")
    assert len(fig.axes) == 2 and len(fig.axes[0].lines) == 3        # two Kp lines + the internal-only line
    fig2 = m.fig_scales([("a", 0.95, 1.02, "n1"), ("b", 0.98, 1.0, "n2")])
    assert len(fig2.axes) == 1
