"""Phase 2a validation: back-tracer in a pure axial dipole vs Störmer (vertical), Task 8.

Tolerance approved by JMN (docs/plan.md, Global Constraints): |R_C − R_S| / R_S ≤ 0.01.
Störmer is a physical lower bound (Cooke1985: the penumbra lies between the main cutoff and the Störmer
cutoff), so R_L ≥ R_S − ΔR. Warning written before running (docs/plan.md, Task 8): at mid-latitudes the
penumbra may push R_C above R_S by more than 1 % for physical reasons; if so, the tolerance is NOT changed.
"""
import math

import numpy as np
import pytest

from cutoff.constants import A_REF_KM
from cutoff.field import DipoleField, IGRFField
from cutoff.scan import cutoffs, scan_rigidity
from cutoff.stormer import dipole_M_GV, stormer_vertical_GV

LATS = [0.0, 10.0, 20.0, 30.0, 40.0]   # geomagnetic latitude (axial dipole → geographic; spherical Earth)
EPOCH = 2027.0
R0_A = 1.0 + 20.0 / A_REF_KM


_SHADOW = pytest.mark.xfail(strict=True, reason=(
    "record (JMN 2026-12-01, NOTES.md): with the solid Earth the vertical cutoff exceeds Störmer at 10-40 deg "
    "(+3.3/+13.2/+15.5/+7.1 %, Earth's shadow cone; LOG.md). Marked strict xfail on 2026-12-04 (review 2026-12-03 "
    "item 4, approved by JMN 'Apruebo todo') so `pytest -m slow` can be green; the assertion is unchanged."))


@pytest.mark.slow
@pytest.mark.parametrize("lat", [LATS[0]] + [pytest.param(v, marks=_SHADOW) for v in LATS[1:]])
def test_trace_matches_stormer(lat):
    g10, g11, h11 = IGRFField(EPOCH).g10_g11_h11_nT
    B0_T = math.sqrt(g10**2 + g11**2 + h11**2) * 1e-9
    M = dipole_M_GV(g10, g11, h11)
    field = DipoleField(np.array([0.0, 0.0, -1.0]), B0_T)
    lam = math.radians(lat)
    up = np.array([math.cos(lam), 0.0, math.sin(lam)])
    x0 = R0_A * up
    R_S = stormer_vertical_GV(lat, R0_A, M)
    scan = scan_rigidity(field, x0, up, 1.5 * R_S, n_workers=8, earth="sphere")
    c = cutoffs(scan)
    print(f"\nlat={lat} R_S={R_S:.4f} R_U={c['R_U_GV']:.2f} R_L={c['R_L_GV']:.2f} R_C={c['R_C_GV']:.2f} "
          f"rel={(c['R_C_GV'] - R_S) / R_S:+.4%} n_trapped={scan.n_trapped} n={len(scan.fates)}")
    assert c["R_L_GV"] >= R_S - 0.01
    assert abs(c["R_C_GV"] - R_S) / R_S <= 0.01


@pytest.mark.slow
@pytest.mark.parametrize("lat", LATS)
def test_trace_without_solid_earth_matches_stormer(lat):
    """Störmer theory has no solid Earth: the forbidden cone is defined "in the absence of the solid earth"
    (Cooke1985 p. 330); with no physical barrier, re-entrant trajectories "may be allowed, illustrating one of
    the differences between Störmer theory and trajectory calculations" (SmartSheaFluckiger2000 p. 311).
    Same tracer, same scan, earth="none". Added 2026-11-30 after test_trace_matches_stormer failed at
    10°–40° (LOG.md); the tolerance is the one approved for phase 2a (1 %), not a new one."""
    g10, g11, h11 = IGRFField(EPOCH).g10_g11_h11_nT
    B0_T = math.sqrt(g10**2 + g11**2 + h11**2) * 1e-9
    M = dipole_M_GV(g10, g11, h11)
    field = DipoleField(np.array([0.0, 0.0, -1.0]), B0_T)
    lam = math.radians(lat)
    up = np.array([math.cos(lam), 0.0, math.sin(lam)])
    x0 = R0_A * up
    R_S = stormer_vertical_GV(lat, R0_A, M)
    scan = scan_rigidity(field, x0, up, 1.5 * R_S, n_workers=8, earth="none")
    c = cutoffs(scan)
    print(f"\n[no Earth] lat={lat} R_S={R_S:.4f} R_U={c['R_U_GV']:.2f} R_L={c['R_L_GV']:.2f} "
          f"R_C={c['R_C_GV']:.2f} rel={(c['R_C_GV'] - R_S) / R_S:+.4%} n_trapped={scan.n_trapped} n={len(scan.fates)}")
    assert c["R_L_GV"] >= R_S - 0.01
    assert abs(c["R_C_GV"] - R_S) / R_S <= 0.01
