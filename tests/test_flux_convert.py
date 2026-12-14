"""Unit conversions and bin averaging for phase 3 (fast). Tolerances fixed before the implementation."""
import numpy as np
import pytest
import sympy as sp
from scipy import constants

from flux.convert import (MUON_MASS_GeV, bin_average_loglog, dNdp_from_dNdEk,
                          momentum_from_kinetic_GeV)


def test_muon_mass_is_codata():
    mev = constants.physical_constants["muon mass energy equivalent in MeV"][0]
    assert MUON_MASS_GeV == pytest.approx(mev / 1e3, rel=1e-12)


def test_momentum_from_kinetic_closed_form():
    m = MUON_MASS_GeV
    Ek = np.array([0.1, 1.0, 10.0, 1e3])
    p = momentum_from_kinetic_GeV(Ek, m)
    assert np.allclose(p, np.sqrt(Ek * (Ek + 2 * m)), rtol=1e-14)


def test_jacobian_matches_sympy():
    # dN/dp = dN/dEk * dEk/dp, with Ek = sqrt(p^2 + m^2) - m  ->  dEk/dp = p / E
    p, m = sp.symbols("p m", positive=True)
    Ek = sp.sqrt(p**2 + m**2) - m
    dEk_dp = sp.simplify(sp.diff(Ek, p))
    assert sp.simplify(dEk_dp - p / sp.sqrt(p**2 + m**2)) == 0
    f = sp.lambdify((p, m), dEk_dp)
    for pv in (0.3, 1.0, 5.0, 100.0):
        Ekv = float(Ek.subs({p: pv, m: MUON_MASS_GeV}))
        assert dNdp_from_dNdEk(np.array([Ekv]), np.array([1.0]), MUON_MASS_GeV)[0] == pytest.approx(
            f(pv, MUON_MASS_GeV), rel=1e-12)


def test_particle_number_conserved_in_a_bin():
    # integral of dN/dEk over [Ek1, Ek2] equals integral of dN/dp over [p1, p2]
    m = MUON_MASS_GeV
    Ek = np.geomspace(0.2, 2.0, 200001)
    dNdEk = Ek ** -2.7
    p = momentum_from_kinetic_GeV(Ek, m)
    dNdp = dNdp_from_dNdEk(Ek, dNdEk, m)
    n_E = np.trapezoid(dNdEk, Ek)
    n_p = np.trapezoid(dNdp, p)
    assert n_p == pytest.approx(n_E, rel=1e-8)


def test_bin_average_power_law_exact():
    x = np.geomspace(0.1, 1000.0, 121)
    gamma = 2.7
    y = 3.0 * x ** -gamma
    lo, hi = 1.05, 1.21
    exact = 3.0 * (hi ** (1 - gamma) - lo ** (1 - gamma)) / ((1 - gamma) * (hi - lo))
    assert bin_average_loglog(x, y, lo, hi) == pytest.approx(exact, rel=1e-6)


def test_bin_average_rejects_out_of_range():
    x = np.geomspace(1.0, 10.0, 11)
    with pytest.raises(ValueError):
        bin_average_loglog(x, x**-2, 0.5, 2.0)
