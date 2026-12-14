"""Vertical atmospheric muon spectra with MCEq and a sharp geomagnetic cutoff (phase 3; decisions in docs/NOTES.md).

Output units: momentum p_GeVc [GeV/c]; differential fluxes dN/dp in [m^-2 s^-1 sr^-1 (GeV/c)^-1].
MCEq returns dN/dEk in [cm^-2 s^-1 sr^-1 GeV^-1]; we request ``return_as="kinetic energy"`` and convert ourselves.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np

from flux.convert import MUON_MASS_GeV, dNdp_from_dNdEk, momentum_from_kinetic_GeV

CM2_PER_M2 = 1e4  # MCEq fluxes are per cm^2


@dataclass(frozen=True)
class FluxModel:
    """Model choices (docs/NOTES.md, "Fase 3: decisiones delegadas")."""
    interaction_model: str = "SIBYLL23D"
    primary: str = "GSF2026.1"            # "GSF<version>" or "H3a"
    time_interval: tuple | str | None = None   # GSF only: (YYYYMM start incl., YYYYMM end excl.), "LIS" or None (SC24 avg)
    density: tuple = ("CORSIKA", ("BK_USStd", None))
    theta_deg: float = 0.0

    def as_dict(self):
        d = asdict(self)
        d["time_interval"] = list(self.time_interval) if isinstance(self.time_interval, tuple) else self.time_interval
        return d


def make_primary(model: FluxModel, cutoff_GV: float | None):
    """Primary flux object with a sharp vertical rigidity cutoff applied per nucleus (None or 0 = no cutoff)."""
    import crflux.models as pm
    if model.primary.startswith("GSF"):
        return pm.GlobalSplineFit(version=model.primary[3:], time_interval=model.time_interval,
                                  geomagnetic_cutoff=cutoff_GV or None, cutoff_width=0)
    if model.primary == "H3a":
        if model.time_interval is not None:
            raise ValueError("H3a has no solar modulation; time_interval must be None")
        return pm.HillasGaisser2012("H3a", geomagnetic_cutoff=cutoff_GV or None)
    raise ValueError(f"unknown primary {model.primary!r}")


def _bin_averaged_class():
    from crflux.models import PrimaryFlux

    class BinAveragedCutoffPrimary(PrimaryFlux):
        """Sharp per-nucleus cutoff, discretized as a bin average on the MCEq energy grid.

        MCEq sets its initial state from ``p_and_n_flux`` at the bin centres (``MCEqRun.set_primary_model``), so a
        sharp cutoff evaluated at points moves in steps of one bin (~26 % in rigidity). Here, in every bin of total
        energy per nucleon [E_i, E_i+1), the uncut flux at the centre is scaled by the fraction of the bin's flux that
        survives the cutoff, F_i = int Phi_cut dE / int Phi_nocut dE (midpoint rule on ``n_sub`` log cells; cells next to
        a threshold are re-integrated with ``n_ref`` sub-cells),
        separately for protons and neutrons. Bins without a threshold inside are unchanged (F = 1 or 0).
        Rationale and tests: docs/NOTES.md ("Discretización del corte"), tests/test_flux_mceq.py.
        """

        def __init__(self, cut, nocut, edges_total_GeV, n_sub=256, n_ref=32):
            super().__init__(geomagnetic_cutoff=None)
            self.cut, self.nocut = cut, nocut
            self.edges = np.asarray(edges_total_GeV, dtype=float)
            self.name = (f"{getattr(nocut, 'name', 'primary')} "
                         f"(bin-averaged sharp cutoff {getattr(cut, 'geomagnetic_cutoff', None)} GV)")
            self.sname = getattr(nocut, "sname", "primary")
            self.nucleus_ids = getattr(nocut, "nucleus_ids", None)
            lo, hi = self.edges[:-1], self.edges[1:]
            nb = len(lo)
            # cell edges (log-uniform) inside every bin, then the log-midpoint rule
            ce = lo[:, None] * (hi / lo)[:, None] ** (np.arange(n_sub + 1) / n_sub)[None, :]
            sums = self._cells(cut, nocut, ce[:, :-1], ce[:, 1:])
            # refine the cells where the surviving ratio changes between neighbours (a threshold lies within one
            # cell of there): re-integrate them with n_ref sub-cells (independent review 2026-12-02, minor 1)
            r = np.stack([np.divide(sums[0], sums[2], out=np.zeros_like(sums[0]), where=sums[2] > 0),
                          np.divide(sums[1], sums[3], out=np.zeros_like(sums[1]), where=sums[3] > 0)])
            jump = np.any(np.abs(np.diff(r, axis=2)) > 1e-9, axis=0)       # (nb, n_sub - 1); ignore round-off
            mark = np.zeros((nb, n_sub), dtype=bool)
            mark[:, :-1] |= jump
            mark[:, 1:] |= jump
            bi, ci = np.nonzero(mark)
            if len(bi):
                a, b = ce[bi, ci], ce[bi, ci + 1]
                fe = a[:, None] * (b / a)[:, None] ** (np.arange(n_ref + 1) / n_ref)[None, :]
                fine = self._cells(cut, nocut, fe[:, :-1], fe[:, 1:]).sum(axis=2)   # (4, n_marked)
                for k in range(4):
                    sums[k][bi, ci] = fine[k]
            tot = sums.sum(axis=2)
            self.f_p = np.divide(tot[0], tot[2], out=np.zeros(nb), where=tot[2] > 0)
            self.f_n = np.divide(tot[1], tot[3], out=np.zeros(nb), where=tot[3] > 0)
            self.n_refined_cells = int(len(bi))

        @staticmethod
        def _cells(cut, nocut, a, b):
            """Midpoint-rule integrals over log cells [a, b): array (4, *a.shape) = p_cut, n_cut, p_0, n_0."""
            mid = np.sqrt(a * b)
            dE = b - a
            _, pc, nc = cut.p_and_n_flux(mid.ravel())
            _, p0, n0 = nocut.p_and_n_flux(mid.ravel())
            return np.stack([v.reshape(mid.shape) * dE for v in (pc, nc, p0, n0)])

        def p_and_n_flux(self, E):
            E = np.atleast_1d(np.asarray(E, dtype=float))
            idx = np.searchsorted(self.edges, E, side="right") - 1
            if np.any(idx < 0) or np.any(idx >= len(self.edges) - 1):
                raise ValueError("energy outside the bin edges of the cutoff discretization")
            _, p0, n0 = self.nocut.p_and_n_flux(E)
            p, n = p0 * self.f_p[idx], n0 * self.f_n[idx]
            tot = p + n
            return np.divide(p, tot, out=np.zeros_like(tot), where=tot > 0), p, n

        def tot_nucleon_flux(self, E):
            return np.sum(self.p_and_n_flux(E)[1:], axis=0)

        def _nucleus_flux(self, corsika_id, E):
            raise NotImplementedError("per-nucleus flux is not defined for the bin-averaged nucleon flux")

    return BinAveragedCutoffPrimary


def __getattr__(name):
    if name == "BinAveragedCutoffPrimary":
        return _bin_averaged_class()
    raise AttributeError(name)


@dataclass
class Spectrum:
    depth_gcm2: float
    p_GeVc: np.ndarray
    mup: np.ndarray
    mum: np.ndarray
    meta: dict = field(default_factory=dict)

    @property
    def total(self):
        return self.mup + self.mum


class MuonFluxCalculator:
    """Builds the MCEq matrices once per (interaction model, density model, zenith); primaries can be swapped."""

    def __init__(self, model: FluxModel):
        import MCEq.config as config
        from MCEq.core import MCEqRun
        config.debug_level = 0
        self.model = model
        self.run = MCEqRun(interaction_model=model.interaction_model, primary_model=None,
                           theta_deg=model.theta_deg, density_model=model.density)
        self.mass_GeV = {s: self.run.pman[s].mass for s in ("mu+", "mu-")}
        self.cutoff_n_sub = 256   # log cells per bin of the bin-averaged cutoff (convergence parameter)

    def set_primary_options(self, primary: str, time_interval=None):
        """Change only the primary model and its solar modulation (matrices are kept). Validated before assignment."""
        from dataclasses import replace
        new = replace(self.model, primary=primary, time_interval=time_interval)
        make_primary(new, None)  # raises ValueError on an invalid combination
        self.model = new

    def set_theta(self, theta_deg: float):
        """Change the zenith angle (geometry only; matrices kept). Depths become slant depths along that zenith."""
        from dataclasses import replace
        if not 0.0 <= theta_deg < 90.0:
            raise ValueError("theta_deg must be in [0, 90)")
        self.run.set_theta_deg(theta_deg)
        self.model = replace(self.model, theta_deg=theta_deg)

    @property
    def surface_depth_gcm2(self) -> float:
        """Slant depth of the model atmosphere at altitude 0 (MCEq ``max_X``)."""
        return float(self.run.density_model.max_X)

    def depth_at_altitude_gcm2(self, alt_m: float) -> float:
        """Slant (vertical for theta 0) depth of the model atmosphere at altitude ``alt_m`` above its surface."""
        return float(self.run.density_model.h2X(alt_m * 100.0))

    def spectra(self, cutoff_GV: float | None, depths_gcm2) -> list[Spectrum]:
        depths = np.asarray(sorted(depths_gcm2), dtype=float)
        if np.any(depths >= self.surface_depth_gcm2) or np.any(depths <= 0):
            raise ValueError(f"depths must be in (0, {self.surface_depth_gcm2:.2f}) g/cm2, got {depths}")
        if cutoff_GV:
            m_avg = 0.5 * (self.run.pman[(2212, 0)].mass + self.run.pman[(2112, 0)].mass)  # as in set_primary_model
            edges = np.asarray(self.run.e_bins, dtype=float) + m_avg
            prim = _bin_averaged_class()(make_primary(self.model, cutoff_GV), make_primary(self.model, None), edges,
                                         n_sub=getattr(self, "cutoff_n_sub", 256))
        else:
            prim = make_primary(self.model, None)
        self.run.set_primary_model(prim)
        _reset_path_if_grid_changes(self.run, depths)
        self.run.solve(int_grid=depths)
        if len(self.run.grid_sol) != len(depths):
            raise RuntimeError("MCEq did not record every requested depth")
        Ek = np.asarray(self.run.e_grid, dtype=float)
        out = []
        for i, X in enumerate(depths):
            sp = {}
            for s in ("mu+", "mu-"):
                dNdEk = self.run.get_solution("total_" + s, grid_idx=i, return_as="kinetic energy") * CM2_PER_M2
                sp[s] = dNdp_from_dNdEk(Ek, dNdEk, self.mass_GeV[s])
            p = momentum_from_kinetic_GeV(Ek, self.mass_GeV["mu+"])
            out.append(Spectrum(float(X), p, sp["mu+"], sp["mu-"],
                                meta={"cutoff_GV": cutoff_GV, **self.model.as_dict()}))
        return out


def _reset_path_if_grid_changes(run, depths):
    """Force MCEq to recompute its integration path when the depth grid changes shape.

    ``MCEqRun._calculate_integration_path`` compares ``np.all(int_grid == self.int_grid)``; with arrays of different
    lengths (both > 1) NumPy raises instead of returning False (independent review, 2026-12-02).
    """
    old = getattr(run, "int_grid", None)
    if old is not None and np.shape(old) != np.shape(depths):
        run.integration_path = None


def integral_flux(spec: Spectrum, p_min_GeVc: float, p_max_GeVc: float | None = None, which="total") -> float:
    """Integral intensity above p_min [m^-2 s^-1 sr^-1] along the spectrum's zenith (vertical unless set_theta was
    used); trapezoid in log p on the MCEq grid."""
    y = getattr(spec, which)
    p = spec.p_GeVc
    hi = p[-1] if p_max_GeVc is None else p_max_GeVc
    if p_min_GeVc < p[0]:
        raise ValueError("p_min below the MCEq grid")
    if not p_min_GeVc < hi <= p[-1]:
        raise ValueError(f"p_max must be in (p_min, {p[-1]:.4g}] GeV/c, got {hi}")
    xs = np.geomspace(p_min_GeVc, hi, 2000)
    pos = y > 0
    ys = np.exp(np.interp(np.log(xs), np.log(p[pos]), np.log(y[pos])))
    return float(np.trapezoid(ys, xs))


__all__ = ["FluxModel", "MuonFluxCalculator", "Spectrum", "integral_flux", "make_primary", "MUON_MASS_GeV"]


def msis_at_site(lon_deg: float, lat_deg: float, month: str):
    """NRLMSISE-00 density model of MCEq evaluated at a site's coordinates (lon east-positive in [-180, 180]).

    Built from a named location (only to initialize the C structure) and moved with the public
    ``set_location_coord``; the wrapper's density cache (``last_alt``) and local solar time (``lst``) are reset,
    because ``set_location_coord`` leaves both from the named location. Surface (h = 0) is sea level.
    """
    from MCEq.geometry.density_profiles import MSIS00Atmosphere
    atm = MSIS00Atmosphere("Tsukuba", month)
    atm.set_location_coord(lon_deg, lat_deg)
    m = atm._msis
    m.inp.lst = type(m.inp.lst)(m.inp.sec.value / 3600.0 + lon_deg / 15.0)
    m.last_alt = None
    return atm
