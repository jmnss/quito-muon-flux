"""Rigidity scan and R_U / R_L / R_C (Task 7). Synthetic fate sequences, no tracing.

Definitions (SmartShea2019 p. 2; Cooke1985 pp. 330-331; Kruchinin2025 p. 120 "Reff = Ru – nallowed ΔR"):
R_U = lowest allowed rigidity above the first (highest) forbidden one; R_L = lowest allowed rigidity of the scan;
R_C = R_U − ΔR · (number of allowed points below R_U).
"""
from dataclasses import dataclass

import numpy as np
import pytest

from cutoff.scan import ScanResult, cutoffs, save_scan_csv, scan_rigidity


def fake(rigidities, fates_str):
    m = {"A": "allowed", "F": "forbidden_crash", "T": "forbidden_trapped"}
    fates = [m[c] for c in fates_str]
    return ScanResult(np.array(rigidities, dtype=float), fates, sum(f == "forbidden_trapped" for f in fates), 0.01)


def test_cutoffs_no_penumbra():
    c = cutoffs(fake([10.00, 9.99, 9.98, 9.97, 9.96, 9.95], "AAAFFF"))
    assert c == pytest.approx({"R_U_GV": 9.98, "R_L_GV": 9.98, "R_C_GV": 9.98})


def test_cutoffs_with_penumbra():
    R = [10.00 - 0.01 * i for i in range(10)]
    c = cutoffs(fake(R, "AAFAFAFFFF"))
    assert c == pytest.approx({"R_U_GV": 9.99, "R_L_GV": 9.95, "R_C_GV": 9.97})


def test_cutoffs_trapped_counts_as_forbidden():
    R = [10.00 - 0.01 * i for i in range(6)]
    assert cutoffs(fake(R, "AATAFF")) == pytest.approx({"R_U_GV": 9.99, "R_L_GV": 9.97, "R_C_GV": 9.98})


# ---- scan driver, with an injected fate function (no tracing) ----------------------------------------

@dataclass
class _Res:
    fate: str
    s_final_a: float = 1.0
    n_steps: int = 1
    max_abs_u_drift: float = 0.0


def _fates_by_threshold(field, x0, u0, R_GV, **kw):
    """Allowed above 10.0 GV, a penumbra band allowed at 9.50 GV, trapped at 9.40, forbidden otherwise."""
    if R_GV > 10.0 - 1e-9 or abs(R_GV - 9.50) < 1e-9:
        return _Res("allowed")
    if abs(R_GV - 9.40) < 1e-9:
        return _Res("forbidden_trapped")
    return _Res("forbidden_crash")


def _always_forbidden(field, x0, u0, R_GV, **kw):
    return _Res("forbidden_crash")


def test_first_point_forbidden_raises():
    with pytest.raises(ValueError, match="start rigidity not allowed"):
        scan_rigidity(None, None, None, 12.0, trace_fn=_always_forbidden)


def test_stops_after_forbidden_run():
    s = scan_rigidity(None, None, None, 10.20, trace_fn=_fates_by_threshold)
    # grid 10.20, 10.19, ..., the last allowed is 9.50; then 1.00 GV of forbidden = 101 points (9.49 .. 8.49)
    assert s.rigidities_GV[0] == pytest.approx(10.20)
    assert s.rigidities_GV[-1] == pytest.approx(8.49)
    assert np.allclose(np.diff(s.rigidities_GV), -0.01)
    assert sum(f != "allowed" for f in s.fates[-101:]) == 101 and s.fates[-102] == "allowed"


def test_trapped_counted():
    s = scan_rigidity(None, None, None, 10.20, trace_fn=_fates_by_threshold)
    assert s.n_trapped == 1
    c = cutoffs(s)
    assert c["R_U_GV"] == pytest.approx(10.00) and c["R_L_GV"] == pytest.approx(9.50)
    assert c["R_C_GV"] == pytest.approx(9.99)


def test_start_snapped_to_grid():
    """A start of 10.234 GV is rounded up onto the dR grid: first rigidity 10.24 GV."""
    s = scan_rigidity(None, None, None, 10.234, trace_fn=_fates_by_threshold)
    assert s.rigidities_GV[0] == pytest.approx(10.24)


def test_parallel_equals_serial():
    a = scan_rigidity(None, None, None, 10.20, trace_fn=_fates_by_threshold, n_workers=1)
    b = scan_rigidity(None, None, None, 10.20, trace_fn=_fates_by_threshold, n_workers=3)
    assert np.array_equal(a.rigidities_GV, b.rigidities_GV) and a.fates == b.fates


def test_save_csv(tmp_path):
    s = scan_rigidity(None, None, None, 10.20, trace_fn=_fates_by_threshold)
    p = save_scan_csv(s, tmp_path / "scan.csv")
    lines = p.read_text().splitlines()
    assert lines[0] == "rigidity_GV,fate,s_final_a,n_steps,max_abs_u_drift"
    assert len(lines) == 1 + len(s.fates) and lines[1].startswith("10.20,allowed")


def test_cutoffs_first_point_forbidden_raises():
    """Deferred minor of the 2a review: cutoffs() on a scan that starts forbidden must not return R[-1] as R_U."""
    with pytest.raises(ValueError, match="start rigidity not allowed"):
        cutoffs(fake([10.00, 9.99, 9.98, 9.97], "FAFF"))


def test_cutoffs_require_allowed_margin_above_RU():
    """Review 2026-12-02 (2b, important 1): a start inside an allowed band of the penumbra would give a wrong R_U/R_C
    silently. With min_allowed_above_GV, cutoffs() requires that many GV of consecutive allowed points above R_U
    (the start counts) and raises otherwise; without it, behaviour is unchanged."""
    R = [10.00 - 0.01 * i for i in range(8)]
    seq = "AAAFAFFF"                                   # 3 allowed points (0.02 GV span above R_U = 9.98)
    assert cutoffs(fake(R, seq))["R_U_GV"] == pytest.approx(9.98)
    assert cutoffs(fake(R, seq), min_allowed_above_GV=0.02)["R_U_GV"] == pytest.approx(9.98)
    with pytest.raises(ValueError, match="allowed margin"):
        cutoffs(fake(R, seq), min_allowed_above_GV=0.03)


# ---- wide forbidden gaps inside the penumbra (external audit 2026-12-07, CR-2) -------------------------
# The stop rule of 1.00 GV ended the scan of USFQ (Z 60, Az 180) inside a 1.26 GV forbidden gap (11.82-10.57 GV) and
# lost a real allowed band (10.56-10.45 GV). FORBIDDEN_RUN_GV is the production value (docs/NOTES.md 2026-12-07).

def _band_below_gap(R_top, R_band_hi, R_band_lo):
    """Allowed for R >= R_top and in [R_band_lo, R_band_hi]; forbidden elsewhere."""
    def fate(field, x0, u0, R_GV, **kw):
        ok = R_GV >= R_top - 1e-9 or R_band_lo - 1e-9 <= R_GV <= R_band_hi + 1e-9
        return _Res("allowed" if ok else "forbidden_crash")
    return fate


@pytest.mark.parametrize("R_top,R_hi,R_lo", [(11.83, 10.56, 10.45),     # 1.26 GV gap, the USFQ (60, 180) case
                                             (14.00, 9.80, 9.71)])      # 4.19 GV gap
def test_production_stop_rule_crosses_wide_gap(R_top, R_hi, R_lo):
    from cutoff.scan import FORBIDDEN_RUN_GV
    s = scan_rigidity(None, None, None, R_top + 0.5, forbidden_run_GV=FORBIDDEN_RUN_GV,
                      trace_fn=_band_below_gap(R_top, R_hi, R_lo))
    c = cutoffs(s)
    n_band = round((R_hi - R_lo) / 0.01) + 1
    assert c["R_U_GV"] == pytest.approx(R_top)
    assert c["R_L_GV"] == pytest.approx(R_lo)
    assert c["R_C_GV"] == pytest.approx(R_top - 0.01 * n_band)


def test_production_stop_rule_covers_otso_penumbrae():
    """OTSO scans down to 0 GV (no stop rule). A gap is narrower than its penumbra R_U - R_L, so a stop rule larger than
    the widest penumbra of OTSO's USFQ sky maps (IGRF-14 and dipole, Z 0-75, dR 0.01) cannot miss an OTSO band there."""
    import csv
    from pathlib import Path
    from cutoff.scan import FORBIDDEN_RUN_GV
    run = Path(__file__).resolve().parents[1] / "runs" / "20261204-0212_otso-skymap-fine-usfq_a09ed8b"
    widths = []
    for name in ("igrf_ours", "dipole_ours"):
        with open(run / f"otso_skymap_{name}_dR0.01.csv") as fh:
            widths += [float(r["Ru [GV]"]) - float(r["Rl [GV]"]) for r in csv.DictReader(fh)]
    assert len(widths) > 200
    assert max(widths) < FORBIDDEN_RUN_GV


def test_second_allowed_band_at_usfq_south_is_real():
    """Real tracer, IGRF-14 2027.0, USFQ (Z 60, Az 180): 10.50 GV escapes, the gap above it (11.20 GV) does not.
    Reference: OTSO R_L = 10.45 GV at this direction (runs/20261204-0212_otso-skymap-fine-usfq_a09ed8b)."""
    from cutoff.coords import arrival_direction_unit, geodetic_to_cartesian_a
    from cutoff.field import IGRFField
    from cutoff.sites import load_site
    from cutoff.tracer import trace
    site, field = load_site("usfq_cumbaya"), IGRFField(2027.0)
    x0 = geodetic_to_cartesian_a(site.lat_deg, site.lon_deg, 20.0)
    u0 = arrival_direction_unit(site.lat_deg, site.lon_deg, 60.0, 180.0)
    assert trace(field, x0, u0, 10.50).fate == "allowed"
    assert trace(field, x0, u0, 11.20).fate == "forbidden_crash"
    assert trace(field, x0, u0, 10.20).fate == "forbidden_crash"
