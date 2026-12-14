"""Kinematic conversions and bin averaging for muon spectra.

Units: energies and momenta in GeV (GeV/c), fluxes per GeV or per GeV/c (any area/solid-angle/time unit, unchanged).
"""
import numpy as np
from scipy import constants

#: Muon rest energy in GeV (CODATA via scipy.constants).
MUON_MASS_GeV = constants.physical_constants["muon mass energy equivalent in MeV"][0] / 1e3


def momentum_from_kinetic_GeV(Ek_GeV, mass_GeV=MUON_MASS_GeV):
    """Momentum p [GeV/c] from kinetic energy Ek [GeV]: p = sqrt(Ek (Ek + 2 m))."""
    Ek_GeV = np.asarray(Ek_GeV, dtype=float)
    return np.sqrt(Ek_GeV * (Ek_GeV + 2.0 * mass_GeV))


def dNdp_from_dNdEk(Ek_GeV, dNdEk, mass_GeV=MUON_MASS_GeV):
    """Differential flux per unit momentum from flux per unit kinetic energy.

    dN/dp = dN/dEk * dEk/dp, with dEk/dp = p/E (E = Ek + m, total energy). Verified with SymPy in tests.
    Note: MCEq 1.4.3 ``return_as="total momentum"`` uses the inverse factor (docs/NOTES.md); do not use it.
    """
    Ek_GeV = np.asarray(Ek_GeV, dtype=float)
    p = momentum_from_kinetic_GeV(Ek_GeV, mass_GeV)
    return np.asarray(dNdEk, dtype=float) * p / (Ek_GeV + mass_GeV)


def bin_average_loglog(x, y, lo, hi, n=401):
    """Average of y(x) over [lo, hi], with y interpolated linearly in (log x, log y).

    ``x`` must be increasing and cover [lo, hi]; ``y`` must be positive there.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if lo < x[0] or hi > x[-1] or not lo < hi:
        raise ValueError(f"bin [{lo}, {hi}] outside the grid [{x[0]}, {x[-1]}]")
    xs = np.geomspace(lo, hi, n)
    ys = np.exp(np.interp(np.log(xs), np.log(x), np.log(y)))
    return np.trapezoid(ys, xs) / (hi - lo)
