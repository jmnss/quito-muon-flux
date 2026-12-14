"""Phase 2c: external field (T89c) and GSM frame. Tolerances fixed before the comparison with OTSO
(docs/NOTES.md, "Fase 2c"). The geometric sanity tests (Sun declination/longitude, tilt bounds) were written
after a smoke print of sun_unit_geo and the June tilt range; their bounds come from geometry, not from that print.
"""
import csv
import datetime as dt
import math
from pathlib import Path

import erfa
import numpy as np
import pytest

from cutoff.external import T89Field, gsm_matrix, kp_to_iopt, sun_unit_geo
from cutoff.field import IGRFField

DATA = Path(__file__).parent / "data" / "otso_t89c_field_2027.csv"
TOL_INT_REL = 1e-3          # same IGRF-14 coefficients in both codes
TOL_EXT_REL = 0.02          # external part: 2 % of |B_ext(OTSO)| ...
TOL_EXT_ABS_nT = 0.5        # ... plus 0.5 nT


@pytest.fixture(scope="module")
def igrf():
    return IGRFField(2027.0)


def test_sun_direction_solstices():
    eps_deg = math.degrees(erfa.obl06(2461578.0, 0.0))        # mean obliquity near 2027-06-21
    for month, sign in ((6, 1.0), (12, -1.0)):
        s = sun_unit_geo(dt.datetime(2027, month, 21, 12))
        dec = math.degrees(math.asin(s[2]))
        assert sign * dec == pytest.approx(eps_deg, abs=0.3)      # solstice within a day: |dec| > ε − 0.3°
        lon = math.degrees(math.atan2(s[1], s[0]))
        assert abs(lon) < 4.0                                    # |equation of time| < 16 min ↔ 4°


def test_gsm_frame_geometry(igrf):
    m = igrf.dipole().m_unit
    A, psi = gsm_matrix(dt.datetime(2027, 3, 21, 7, 30), m)
    assert np.allclose(A @ A.T, np.eye(3), atol=1e-12)
    assert np.linalg.det(A) == pytest.approx(1.0, abs=1e-12)
    d = -m
    assert abs(A[1] @ d) < 1e-12                 # dipole axis in the X–Z plane
    assert A[2] @ d > 0.0                        # Z towards the northern geomagnetic pole
    assert math.sin(psi) == pytest.approx(A[0] @ d, abs=1e-12)


def test_tilt_extremes_june(igrf):
    m = igrf.dipole().m_unit
    colat_pole = math.degrees(math.acos(-m[2]))
    eps = math.degrees(erfa.obl06(2461578.0, 0.0))
    psis = [math.degrees(gsm_matrix(dt.datetime(2027, 6, 21, h, mi), m)[1]) for h in range(24) for mi in (0, 30)]
    assert max(psis) == pytest.approx(eps + colat_pole, abs=0.5)
    assert min(psis) == pytest.approx(eps - colat_pole, abs=0.5)


@pytest.mark.parametrize("kp,iopt", [(0.0, 1), (0.33, 1), (1.0, 2), (2.67, 4), (3.0, 4), (5.33, 6),
                                     (5.67, 7), (6.0, 7), (9.0, 7)])
def test_kp_to_iopt(kp, iopt):
    assert kp_to_iopt(kp) == iopt


def _rows():
    with open(DATA) as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def test_field_matches_otso_t89c(igrf):
    rows = _rows()
    assert len(rows) == 288
    cache = {}
    worst_int = worst_ext = 0.0
    for r in rows:
        t = dt.datetime.fromisoformat(r["utc"])
        kp = float(r["kp"])
        key = (t, kp)
        if key not in cache:
            cache[key] = T89Field(igrf, min(int(round(kp)) + 1, 7), t)      # OTSO's Kp → IOPT rule
        F = cache[key]
        x = np.array([float(r["x_Re"]), float(r["y_Re"]), float(r["z_Re"])])
        b_int_otso = np.array([float(r[k]) for k in ("Bx_int", "By_int", "Bz_int")])
        b_tot_otso = np.array([float(r[k]) for k in ("Bx_tot", "By_tot", "Bz_tot")])
        b_ext_otso = b_tot_otso - b_int_otso
        b_int = igrf.B_T(x) * 1e9
        b_ext = F.B_ext_T(x) * 1e9
        e_int = np.linalg.norm(b_int - b_int_otso) / np.linalg.norm(b_int_otso)
        e_ext = np.linalg.norm(b_ext - b_ext_otso)
        worst_int = max(worst_int, e_int)
        worst_ext = max(worst_ext, e_ext / (TOL_EXT_REL * np.linalg.norm(b_ext_otso) + TOL_EXT_ABS_nT))
        assert e_int <= TOL_INT_REL, (r, b_int, b_int_otso)
        assert e_ext <= TOL_EXT_REL * np.linalg.norm(b_ext_otso) + TOL_EXT_ABS_nT, (r, b_ext, b_ext_otso)
    print(f"worst internal rel {worst_int:.2e}; worst external / tolerance {worst_ext:.3f}")


@pytest.mark.parametrize("kp", [1.5, 2.5, 0.5, 4.1])
def test_kp_to_iopt_rejects_values_not_in_thirds(kp):
    with pytest.raises(ValueError):
        kp_to_iopt(kp)


def test_t89field_rejects_non_utc_aware_time(igrf):
    t = dt.datetime(2027, 3, 21, 6, tzinfo=dt.timezone(dt.timedelta(hours=-5)))
    with pytest.raises(ValueError):
        T89Field(igrf, 1, t)
    T89Field(igrf, 1, dt.datetime(2027, 3, 21, 6, tzinfo=dt.timezone.utc))     # aware UTC is fine


def test_t89field_rejects_time_far_from_field_epoch(igrf):
    with pytest.raises(ValueError):
        T89Field(igrf, 1, dt.datetime(2029, 6, 1))


def test_total_field_is_internal_plus_external(igrf):
    """B_T is what the tracer calls (external audit 2026-12-07, mutation M10: dropping the external part of B_T survived).
    The part of B_T beyond the internal field must match OTSO's (total − internal), with the tolerance fixed above for the
    external field and the production Kp → IOPT rule (kp_to_iopt)."""
    cache = {}
    n_external_matters = 0
    for r in _rows():
        t, kp = dt.datetime.fromisoformat(r["utc"]), float(r["kp"])
        if (t, kp) not in cache:
            cache[(t, kp)] = T89Field(igrf, kp_to_iopt(kp), t)
        x = np.array([float(r[k]) for k in ("x_Re", "y_Re", "z_Re")])
        beyond_int = (cache[(t, kp)].B_T(x) - igrf.B_T(x)) * 1e9
        ext_otso = np.array([float(r[f"{c}_tot"]) - float(r[f"{c}_int"]) for c in ("Bx", "By", "Bz")])
        tol = TOL_EXT_REL * np.linalg.norm(ext_otso) + TOL_EXT_ABS_nT
        assert np.linalg.norm(beyond_int - ext_otso) <= tol, r
        n_external_matters += np.linalg.norm(ext_otso) > 2 * tol
    assert n_external_matters > 100        # the comparison is not vacuous: without B_ext these rows would fail
