import numpy as np
import pytest
from ppigrf.ppigrf import geod2geoc

from cutoff.constants import A_REF_KM
from cutoff.coords import geodetic_altitude_km, geodetic_to_cartesian_a, geodetic_up_unit
from cutoff.sites import load_site

LATS = (-60.0, -0.198, 0.0, 45.0, 89.9)


def test_matches_ppigrf_geod2geoc():
    for lat in LATS:
        for h in (0.0, 20.0):
            x_km = geodetic_to_cartesian_a(lat, -78.43, h) * A_REF_KM
            r_km = np.linalg.norm(x_km)
            theta_deg = np.degrees(np.arccos(x_km[2] / r_km))
            th_p, r_p, _, _ = geod2geoc(np.array(lat), np.array(h), np.array(0.0), np.array(0.0))
            assert abs(r_km - float(r_p)) < 1e-9
            assert abs(theta_deg - float(th_p)) < 1e-10


def test_longitude_convention():          # east-positive longitude, x axis at lon = 0
    x = geodetic_to_cartesian_a(0.0, 90.0, 0.0)
    assert x[1] > 0 and abs(x[0]) < 1e-12 and abs(x[2]) < 1e-12


def test_altitude_roundtrip():
    for lat in (-80, -0.198, 0, 30, 89.5, 90.0):
        x = geodetic_to_cartesian_a(lat, -78.43, 20.0)
        assert geodetic_altitude_km(x) == pytest.approx(20.0, abs=1e-6)


def test_altitude_far_away():             # r = 25 a on the equator: h = 25 a - WGS84 a
    x = np.array([25.0, 0.0, 0.0])
    assert geodetic_altitude_km(x) == pytest.approx(25 * A_REF_KM - 6378.137, abs=1e-6)


def test_up_is_unit_and_tilted():
    for lat, lon in ((0.0, -78.43), (90.0, 10.0)):
        up = geodetic_up_unit(lat, lon)
        radial = geodetic_to_cartesian_a(lat, lon, 0.0)
        radial = radial / np.linalg.norm(radial)
        assert np.linalg.norm(up) == pytest.approx(1.0) and up == pytest.approx(radial, abs=1e-12)
    up = geodetic_up_unit(45.0, 0.0)
    radial = geodetic_to_cartesian_a(45.0, 0.0, 0.0)
    ang_deg = np.degrees(np.arccos(np.dot(up, radial / np.linalg.norm(radial))))
    assert 0.18 < ang_deg < 0.20        # geodetic - geocentric latitude at 45 deg is ~0.19 deg


def test_up_is_ellipsoid_normal():        # moving along 'up' changes the geodetic altitude, not the position on the ellipsoid
    x0 = geodetic_to_cartesian_a(-33.0, 150.0, 20.0)
    x1 = x0 + geodetic_up_unit(-33.0, 150.0) * (5.0 / A_REF_KM)
    assert np.allclose(x1, geodetic_to_cartesian_a(-33.0, 150.0, 25.0), atol=1e-12)


def test_site_needs_user_input(tmp_path):
    p = tmp_path / "sites.yaml"
    p.write_text("x:\n  name: X\n  lat_deg: NEEDS_USER_INPUT\n  lon_deg: 1.0\n  alt_m: 10\n  source: s\n")
    with pytest.raises(ValueError, match="lat_deg"):
        load_site("x", p)


def test_site_missing_field(tmp_path):
    p = tmp_path / "sites.yaml"
    p.write_text("x:\n  name: X\n  lat_deg: 1.0\n  lon_deg: 1.0\n  source: s\n")
    with pytest.raises(ValueError, match="alt_m"):
        load_site("x", p)


def test_site_unknown_key(tmp_path):
    p = tmp_path / "sites.yaml"
    p.write_text("x:\n  name: X\n")
    with pytest.raises(KeyError):
        load_site("nope", p)


def test_usfq_loads():
    s = load_site("usfq_cumbaya")
    assert s.alt_m == 2320 and s.lat_deg == pytest.approx(-0.1981981981981982)


# --- arrival direction (2026-12-02): geographic azimuth clockwise from north, direction the particle arrives FROM
def test_arrival_direction_vertical_is_up():
    from cutoff.coords import arrival_direction_unit, geodetic_up_unit
    assert np.allclose(arrival_direction_unit(-0.2, -78.4, 0.0, 123.0), geodetic_up_unit(-0.2, -78.4), atol=1e-15)


def test_arrival_direction_horizontal_axes_at_origin():
    from cutoff.coords import arrival_direction_unit
    assert np.allclose(arrival_direction_unit(0.0, 0.0, 90.0, 0.0), [0, 0, 1], atol=1e-15)    # from north
    assert np.allclose(arrival_direction_unit(0.0, 0.0, 90.0, 90.0), [0, 1, 0], atol=1e-15)   # from east
    assert np.allclose(arrival_direction_unit(0.0, 0.0, 90.0, 270.0), [0, -1, 0], atol=1e-15)  # from west


def test_arrival_direction_matches_symmetry_test_convention():
    # tests/test_tracer_symmetry.py: A clockwise from east (A = 90 -> south) <-> geographic azimuth = A + 90
    import math
    from cutoff.coords import arrival_direction_unit
    lam = 0.0
    up, east, north = np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])
    for Z in (15.0, 60.0):
        for A in (0.0, 90.0, 180.0, 270.0, 33.0):
            z, a = math.radians(Z), math.radians(A)
            u_test = math.cos(z) * up + math.sin(z) * (math.cos(a) * east - math.sin(a) * north)
            assert np.allclose(arrival_direction_unit(lam, 0.0, Z, A + 90.0), u_test, atol=1e-14)


def test_arrival_direction_is_unit():
    from cutoff.coords import arrival_direction_unit
    for args in ((-16.35, -68.13, 45.0, 200.0), (50.0, 10.0, 60.0, 10.0)):
        assert np.linalg.norm(arrival_direction_unit(*args)) == pytest.approx(1.0, abs=1e-14)
