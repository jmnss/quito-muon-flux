"""Field evaluators vs ppigrf.igrf_gc (reference implementation of IGRF-14, IAGA-VMOD)."""
import numpy as np
import pytest
from ppigrf.ppigrf import igrf_gc, read_shc, yearfrac_to_datetime

from cutoff.constants import A_REF_KM
from cutoff.field import DipoleField, IGRFField

EPOCH = 2027.0


def _sph_to_cart(Br, Bth, Bph, theta_rad, phi_rad):
    st, ct, sp, cp = np.sin(theta_rad), np.cos(theta_rad), np.sin(phi_rad), np.cos(phi_rad)
    r_hat = np.array([st * cp, st * sp, ct])
    th_hat = np.array([ct * cp, ct * sp, -st])
    ph_hat = np.array([-sp, cp, 0.0])
    return Br * r_hat + Bth * th_hat + Bph * ph_hat


def _ppigrf_cart(x_a, epoch, max_degree=13):
    """ppigrf field at Cartesian x (units of a), rotated to Cartesian, in T."""
    r_a = np.linalg.norm(x_a)
    theta = np.arctan2(np.hypot(x_a[0], x_a[1]), x_a[2])   # arccos(z/r) underflows to 0 at theta ~ 1e-7 deg
    phi = np.arctan2(x_a[1], x_a[0])
    date = yearfrac_to_datetime(np.array([epoch]))[0]
    Br, Bth, Bph = igrf_gc(r_a * A_REF_KM, np.degrees(theta), np.degrees(phi), date, max_degree=max_degree)
    return _sph_to_cart(float(Br.ravel()[0]), float(Bth.ravel()[0]), float(Bph.ravel()[0]), theta, phi) * 1e-9


def _random_points(n, seed=0):
    rng = np.random.default_rng(seed)
    r = rng.uniform(1.0, 25.0, n)
    th = np.arccos(rng.uniform(-0.999, 0.999, n))
    ph = rng.uniform(0.0, 2 * np.pi, n)
    return [ri * np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)]) for ri, t, p in zip(r, th, ph)]


@pytest.fixture(scope="module")
def igrf():
    return IGRFField(EPOCH)


def test_igrf_matches_ppigrf_random(igrf):
    for x in _random_points(200):
        ref = _ppigrf_cart(x, EPOCH)
        assert np.linalg.norm(igrf.B_T(x) - ref) <= 1e-6 * np.linalg.norm(ref)


def test_igrf_matches_ppigrf_at_surface(igrf):   # r = 1: higher degrees matter most here
    for x in _random_points(50, seed=1):
        x = x / np.linalg.norm(x)
        ref = _ppigrf_cart(x, EPOCH)
        assert np.linalg.norm(igrf.B_T(x) - ref) <= 1e-6 * np.linalg.norm(ref)


def test_igrf_near_poles(igrf):
    for theta_deg in (1e-7, 180.0 - 1e-7):
        for phi_deg in (0.0, 123.0):
            t, p = np.radians(theta_deg), np.radians(phi_deg)
            x = 1.2 * np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
            B = igrf.B_T(x)
            ref = _ppigrf_cart(x, EPOCH)
            assert np.all(np.isfinite(B))
            assert np.linalg.norm(B - ref) <= 1e-6 * np.linalg.norm(ref)


def test_igrf_exactly_at_pole_is_finite_and_continuous(igrf):
    B_pole = igrf.B_T(np.array([0.0, 0.0, 1.1]))
    t = np.radians(1e-6)
    B_near = igrf.B_T(1.1 * np.array([np.sin(t), 0.0, np.cos(t)]))
    assert np.all(np.isfinite(B_pole))
    assert np.linalg.norm(B_pole - B_near) <= 1e-6 * np.linalg.norm(B_pole)


def test_dipole_equals_igrf_degree1():
    f1 = IGRFField(EPOCH, max_degree=1)
    d = f1.dipole()
    assert isinstance(d, DipoleField)
    for x in _random_points(50, seed=2):
        assert np.allclose(d.B_T(x), f1.B_T(x), rtol=1e-10, atol=0)


def test_coefficients_at_node_epoch_equal_file():
    g, h = read_shc(IGRFField(2025.0).shc_path)
    f = IGRFField(2025.0)
    g10, g11, h11 = f.g10_g11_h11_nT
    row_g = g.loc[yearfrac_to_datetime(np.array([2025.0]))[0]]
    row_h = h.loc[yearfrac_to_datetime(np.array([2025.0]))[0]]
    assert (g10, g11, h11) == (row_g[(1, 0)], row_g[(1, 1)], row_h[(1, 1)])


def test_epoch_out_of_range():
    with pytest.raises(ValueError):
        IGRFField(2031.0)
    with pytest.raises(ValueError):
        IGRFField(1899.0)


def test_igrf14_is_default():
    assert IGRFField(EPOCH).shc_path.endswith("IGRF14.shc")


def test_max_degree_13_is_identical_to_default(igrf):
    """Degree truncation (TONIGHT.md 2026-12-07, task 2): N = 13 is the whole IGRF-14 series, bit for bit."""
    f13 = IGRFField(EPOCH, max_degree=13)
    for x in _random_points(50, seed=3):
        assert np.array_equal(f13.B_T(x), igrf.B_T(x))


def test_max_degree_1_is_the_dipole_of_the_full_field(igrf):
    """N = 1 against the centred dipole built from the FULL field (what --internal dipole traces); rel. error <= 1e-6."""
    f1, dip = IGRFField(EPOCH, max_degree=1), igrf.dipole()
    for x in _random_points(50, seed=4):
        assert np.linalg.norm(f1.B_T(x) - dip.B_T(x)) <= 1e-6 * np.linalg.norm(dip.B_T(x))


@pytest.mark.parametrize("N", [1, 2, 3, 6])
def test_truncated_field_matches_ppigrf_truncated(N):
    """Intermediate degrees against an independent evaluator (ppigrf.igrf_gc with max_degree=N), at the surface, where
    the dropped degrees weigh most; same 1e-6 relative tolerance as the full-field tests."""
    fN = IGRFField(EPOCH, max_degree=N)
    for x in _random_points(30, seed=5):
        x = x / np.linalg.norm(x)
        ref = _ppigrf_cart(x, EPOCH, max_degree=N)
        assert np.linalg.norm(fN.B_T(x) - ref) <= 1e-6 * np.linalg.norm(ref)
