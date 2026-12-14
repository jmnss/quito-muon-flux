"""Angular integration of I(theta, phi) for a horizontal surface: J = int dphi int I cos(theta) sin(theta) dtheta."""
import numpy as np
import pytest

from flux.angular import horizontal_flux


def test_isotropic_matches_closed_form_fine_grid():
    # I = 1: J(Zmax) = 2 pi * sin^2(Zmax) / 2 = pi sin^2(Zmax)
    z = np.arange(0.0, 60.0 + 1e-9, 1.0)
    I = np.ones((z.size, 8))
    assert horizontal_flux(z, I) == pytest.approx(np.pi * np.sin(np.radians(60.0)) ** 2, rel=1e-3)


def test_azimuth_average_and_units():
    # azimuthal dependence integrates to its mean over equally spaced azimuths (periodic trapezoid)
    z = np.arange(0.0, 60.0 + 1e-9, 0.5)
    az = np.radians(np.arange(0, 360, 45))
    I = 2.0 + np.cos(az)[None, :] * np.ones((z.size, 1))
    assert horizontal_flux(z, I) == pytest.approx(2.0 * np.pi * np.sin(np.radians(60.0)) ** 2, rel=1e-3)


def test_rejects_unsorted_or_mismatched():
    with pytest.raises(ValueError):
        horizontal_flux(np.array([0.0, 30.0, 15.0]), np.ones((3, 8)))
    with pytest.raises(ValueError):
        horizontal_flux(np.array([0.0, 15.0]), np.ones((3, 8)))
