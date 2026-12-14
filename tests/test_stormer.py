"""Störmer cutoff: Cooke1985 p. 330 (vertical = M/4 cos^4(lambda)/r^2, M = 59.6 GV normalised, r in Earth radii)."""
import numpy as np
import pytest

from cutoff.constants import A_REF_KM, A_REF_M, C_M_S, E_C
from cutoff.stormer import (dipole_axis_unit, dipole_M_GV, geomagnetic_latitude_deg, stormer_cutoff_GV,
                            stormer_vertical_GV)


def test_constants_sources():
    import scipy.constants as sc
    assert A_REF_KM == 6371.2 and A_REF_M == 6371.2e3          # Beggan2026 p. 2
    assert C_M_S == sc.c and E_C == sc.e                      # CODATA via scipy


def test_cooke_vertical_equator():            # Cooke1985: M = 59.6 -> vertical = M/4 at lambda = 0, r = 1
    assert stormer_vertical_GV(0.0, 1.0, 59.6) == pytest.approx(14.9, rel=1e-12)


def test_vertical_cos4_and_r2():
    assert stormer_vertical_GV(30.0, 2.0, 59.6) == pytest.approx(14.9 * np.cos(np.radians(30)) ** 4 / 4, rel=1e-12)


def test_vertical_is_vectorised():
    lats = np.array([0.0, 30.0, 60.0])
    out = stormer_vertical_GV(lats, 1.0, 59.6)
    assert out.shape == (3,) and out[0] == pytest.approx(14.9)


def test_general_reduces_to_vertical():
    for lat in (0, 20, 45, 70):
        assert stormer_cutoff_GV(lat, 1.003, 59.6, 0.0, 123.0) == pytest.approx(stormer_vertical_GV(lat, 1.003, 59.6))


def test_east_west_asymmetry():               # A from geomagnetic east: A = 0 (east) -> cos A = 1 -> higher cutoff
    assert stormer_cutoff_GV(0, 1, 59.6, 60, 180) < stormer_vertical_GV(0, 1, 59.6) < stormer_cutoff_GV(0, 1, 59.6, 60, 0)


def test_azimuth_90_equals_vertical_term():   # cos A = 0 removes the Z dependence
    assert stormer_cutoff_GV(10, 1, 59.6, 60, 90) == pytest.approx(stormer_vertical_GV(10, 1, 59.6))


def test_pole_is_zero():
    assert stormer_vertical_GV(90.0, 1.0, 59.6) == pytest.approx(0.0, abs=1e-12)


def test_M_units_sympy():                     # c*B*L has dimensions of V; 59.6 GV <-> B0 = 59.6e9/(c*a)
    from sympy.physics.units import convert_to, meter, second, tesla, volt
    assert convert_to(1 * meter / second * tesla * meter, volt) == 1 * volt
    B0_nT = 59.6e9 / (C_M_S * A_REF_M) * 1e9
    assert dipole_M_GV(-B0_nT, 0.0, 0.0) == pytest.approx(59.6, rel=1e-12)


def test_M_59_6_is_about_0_312_gauss():       # design.md: M = 59.6 GV <-> B0 ~ 0.312 G
    B0_G = 59.6e9 / (C_M_S * A_REF_M) * 1e4
    assert B0_G == pytest.approx(0.312, abs=0.001)


def test_M_uses_all_three_degree1_terms():
    assert dipole_M_GV(-3.0e4, 4.0e3, -1.2e4) == pytest.approx(
        C_M_S * np.sqrt(3.0e4**2 + 4.0e3**2 + 1.2e4**2) * 1e-9 * A_REF_M / 1e9, rel=1e-12)


def test_geomag_lat_axial():                  # moment along -z (g10 < 0): geographic north pole has lambda_m = +90
    m = dipole_axis_unit(-30000.0, 0.0, 0.0)
    assert geomagnetic_latitude_deg(np.array([0, 0, 1.0]), m) == pytest.approx(90.0)
    assert geomagnetic_latitude_deg(np.array([1.0, 0, 0]), m) == pytest.approx(0.0, abs=1e-12)


def test_dipole_axis_unit_components():       # (g11, h11, g10)/B0
    m = dipole_axis_unit(-3.0e4, 4.0e3, -1.2e4)
    assert np.linalg.norm(m) == pytest.approx(1.0)
    assert m == pytest.approx(np.array([4.0e3, -1.2e4, -3.0e4]) / np.sqrt(3.0e4**2 + 4.0e3**2 + 1.2e4**2))


# Beggan2026, Table 3, p. 14: "Magnetic pole position since 1900 determined from IGRF-14", North geomagnetic
# pole longitude (deg). Text p. 13: poles "calculated from the three dipole (n = 1) Gauss coefficients".
# Tolerance 0.005 deg = half of the last printed digit. Latitude: see test_north_geomagnetic_pole_latitude_beggan2026.
@pytest.mark.parametrize("epoch, lon_deg", [(2000.0, -71.57), (2025.0, -72.76), (2030.0, -72.96)])
def test_north_geomagnetic_pole_longitude_beggan2026(epoch, lon_deg):
    from cutoff.field import IGRFField
    north_pole = -dipole_axis_unit(*IGRFField(epoch).g10_g11_h11_nT)
    assert np.degrees(np.arctan2(north_pole[1], north_pole[0])) == pytest.approx(lon_deg, abs=0.005)


# Störmer at an arrival direction given in geographic azimuth (external audit 2026-12-07, ME-1). References: column
# R_Stormer_GV of runs/20261204-0257_compare-directional-usfq_48e0708/field_vs_method.csv, computed by the separate code
# of scripts/feasibility_ew.py (stormer_rows). Cooke1985 p. 330: azimuth clockwise from geomagnetic east.
@pytest.mark.parametrize("Z, Az, R_GV", [(0.0, 0.0, 13.399895000165323), (15.0, 0.0, 13.373785932827454),
                                         (60.0, 0.0, 13.313028088202948), (60.0, 90.0, 27.110643491559237),
                                         (60.0, 180.0, 13.488192934939613), (60.0, 270.0, 9.667315222854741),
                                         (60.0, 315.0, 10.449551851696775)])
def test_stormer_at_geographic_direction(Z, Az, R_GV):
    from cutoff.field import IGRFField
    from cutoff.sites import load_site
    from cutoff.stormer import stormer_at_direction_GV
    s = load_site("usfq_cumbaya")
    R = stormer_at_direction_GV(IGRFField(2027.0).g10_g11_h11_nT, s.lat_deg, s.lon_deg, 20.0, Z, Az)
    assert R == pytest.approx(R_GV, rel=1e-9)


# Beggan2026 (local text literature/text/Beggan2025_IGRF14_EPS.txt), Table 3, p. 14, North geomagnetic pole latitude;
# footnote of the table (text line 641): "Latitudes are provided in the WGS-84 geodetic system". Resolves the former
# NEEDS_REFERENCE on the latitude convention (external audit 2026-12-07). Tolerance 0.005 deg = half of the last printed digit, the one
# already used for the longitude. Not blind: docs/NOTES.md (2026-11-30) had seen agreement within 0.003 deg.
@pytest.mark.parametrize("epoch, lat_deg", [(2000.0, 79.61), (2025.0, 80.85), (2030.0, 81.05)])
def test_north_geomagnetic_pole_latitude_beggan2026(epoch, lat_deg):
    from cutoff.coords import geodetic_to_cartesian_a
    from cutoff.field import IGRFField
    pole = -dipole_axis_unit(*IGRFField(epoch).g10_g11_h11_nT)
    lon = np.degrees(np.arctan2(pole[1], pole[0]))
    # geodetic latitude of the point of the WGS84 surface in the geocentric direction of the pole
    from scipy.optimize import brentq

    def geocentric_excess(lat):
        x = geodetic_to_cartesian_a(lat, lon, 0.0)
        return np.degrees(np.arcsin(x[2] / np.linalg.norm(x))) - np.degrees(np.arcsin(pole[2]))
    assert brentq(geocentric_excess, 70.0, 89.0) == pytest.approx(lat_deg, abs=0.005)
