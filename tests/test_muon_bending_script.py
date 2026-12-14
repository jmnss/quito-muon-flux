"""scripts/muon_bending_estimate.py (T18). Audit 2026-12-09 (R1-G3, R1-C1, R1-G2): the slope is the central one, the
reported estimator is the linear one (the node-wise map put a kink at interior nodes), --p-min must match the map
column, and MCEq's stopping power and depth profile are read in GeV cm²/g and g/cm²."""
import importlib.util
import math
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "mbe", Path(__file__).resolve().parents[1] / "scripts" / "muon_bending_estimate.py")
mbe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mbe)


def test_slope_rad_of_cos_power_map():
    """I = cos^n Z  ->  -d ln I/dZ = n tan Z (per radian), exactly up to the finite difference."""
    n = 2.3
    imap = lambda Z, A: math.cos(math.radians(Z)) ** n   # noqa: E731
    for Z in (30.0, 45.0, 60.0):
        assert mbe.slope_rad(imap, Z, (0.0, 180.0)) == pytest.approx(n * math.tan(math.radians(Z)), rel=1e-6)


def test_p_min_other_than_map_threshold_is_refused():
    """The map column is I_gt1 (p > 1 GeV/c); another --p-min would mix thresholds silently."""
    with pytest.raises(SystemExit):
        mbe.main(["--flux-run", "nonexistent", "--p-min", "0.3"])


def test_linear_shift_sign_and_size():
    """shift = 100 s g (f+ d+ - f- d-): with f+ = f- and d+ = d- it vanishes; it is odd in g."""
    assert mbe.linear_shift_pct(0.05, 1.0, {+1: (0.5, 0.01), -1: (0.5, 0.01)}) == pytest.approx(0.0, abs=1e-15)
    a = mbe.linear_shift_pct(0.05, 1.0, {+1: (0.55, 0.01), -1: (0.45, 0.01)})
    assert a == pytest.approx(100 * 0.05 * 0.1 * 0.01) and mbe.linear_shift_pct(0.05, -1.0, {+1: (0.55, 0.01),
                                                                                             -1: (0.45, 0.01)}) == -a


@pytest.mark.slow
def test_mceq_vertical_loss_matches_pdg():
    """PDG2020-CR p. 7 (literature/text/PDG2020_rev-cosmic-rays.txt l. 328): muons produced at ~15 km "lose about
    2 GeV to ionization before reaching the ground". Tolerance fixed before running: 1.5-2.6 GeV from 15 km to sea
    level, vertical, for a 1 GeV/c muon at the ground (about 2 GeV, with MCEq's table and atmosphere)."""
    from flux.mceq_flux import FluxModel, MuonFluxCalculator
    calc = MuonFluxCalculator(FluxModel())
    calc.set_theta(0.0)
    Xv, dEdX, m = mbe.depth_and_loss(calc, 16000.0)
    import scipy.constants as sc
    assert Xv(0.0) == pytest.approx(sc.atm / sc.g / 10.0, rel=0.03)   # p0/g0 in g/cm² (1 kg/m² = 0.1 g/cm²)
    from scipy.integrate import solve_ivp
    E0 = math.hypot(1.0, m)
    E = solve_ivp(lambda x, E: [dEdX(E[0])], (0.0, Xv(0.0) - Xv(15000.0)), [E0], rtol=1e-9).y[0][-1]
    assert 1.5 <= E - E0 <= 2.6


def test_transport_weights_text_is_read_from_the_weights_run(tmp_path):
    """Audit 2026-12-09 R2-C2/R2-G2: the summary takes the c ranges and the run id from weights.csv, not from a literal."""
    d = tmp_path / "20990101-0000_bending-path-weights-x_abc1234"
    d.mkdir()
    (d / "weights.csv").write_text("zenith_deg,h_prod_km,p_ground_GeVc,p_prod_GeVc,c_decay,c_loss\n"
                                   "45,10,1,2.5,0.5,0.41\n45,20,5,7.5,0.5,0.37\n")
    txt = mbe.transport_weights_text(d)
    assert "0.37–0.41" in txt and "0.50–0.50" in txt and d.name in txt


def test_transport_weights_text_refuses_empty_or_incomplete_csv(tmp_path):
    """Audit 2026-12-09 final round (R1-G3/R1-C1): explicit error, checked before MCEq runs."""
    d = tmp_path / "w"
    d.mkdir()
    (d / "weights.csv").write_text("zenith_deg,h_prod_km,p_ground_GeVc,p_prod_GeVc,c_decay,c_loss\n")
    with pytest.raises(ValueError, match="no rows"):
        mbe.transport_weights_text(d)
    (d / "weights.csv").write_text("zenith_deg,c_decay\n45,0.5\n")
    with pytest.raises(ValueError, match="missing columns"):
        mbe.transport_weights_text(d)
