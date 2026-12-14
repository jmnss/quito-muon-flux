"""MCEq wrapper (phase 3). Slow: builds MCEq matrices (~1 min). Tolerances fixed before running."""
import numpy as np
import pytest

from flux.convert import MUON_MASS_GeV
from flux.mceq_flux import FluxModel, MuonFluxCalculator, Spectrum, integral_flux, make_primary


def test_integral_flux_power_law_exact():
    p = np.geomspace(0.1, 1e4, 300)
    spec = Spectrum(500.0, p, 2.0 * p**-2.7, 1.0 * p**-2.7)
    exact = 3.0 * (1.0**-1.7 - 1e4**-1.7) / 1.7
    assert integral_flux(spec, 1.0) == pytest.approx(exact, rel=1e-4)


def test_gsf_cutoff_is_sharp_in_rigidity():
    prim = make_primary(FluxModel(time_interval=(199909, 199910)), 11.2)
    m_p = 0.938272  # only to place test energies well on each side of the threshold
    E_cut = np.hypot(11.2, m_p)
    assert np.all(prim.nucleus_flux(14, np.array([0.9 * E_cut, 0.99 * E_cut])) == 0)
    assert np.all(prim.nucleus_flux(14, np.array([1.01 * E_cut, 2 * E_cut])) > 0)


def test_h3a_rejects_time_interval():
    with pytest.raises(ValueError):
        make_primary(FluxModel(primary="H3a", time_interval=(199909, 199910)), 11.2)


@pytest.fixture(scope="module")
def calc():
    return MuonFluxCalculator(FluxModel(time_interval=(199909, 199910)))


@pytest.mark.slow
@pytest.mark.xfail(strict=True, reason="record (LOG.md 2026-12-02): MCEq pman uses m_mu = 0.10566 GeV (5 digits), "
                   "rel. diff 1.6e-5 from CODATA > 1e-5; conversions use MCEq's own mass, see the test below")
def test_muon_mass_matches_codata(calc):
    for s in ("mu+", "mu-"):
        assert calc.mass_GeV[s] == pytest.approx(MUON_MASS_GeV, rel=1e-5)


@pytest.mark.slow
def test_depth_beyond_surface_rejected(calc):
    with pytest.raises(ValueError):
        calc.spectra(11.2, [calc.surface_depth_gcm2 + 1.0])


@pytest.mark.slow
def test_depth_altitude_roundtrip_sea_level(calc):
    assert calc.depth_at_altitude_gcm2(0.0) == pytest.approx(calc.surface_depth_gcm2, rel=1e-3)
    assert calc.depth_at_altitude_gcm2(2770.0) < calc.depth_at_altitude_gcm2(30.0)


@pytest.mark.slow
@pytest.mark.xfail(strict=True, reason="record (LOG.md 2026-12-02): with/without-cutoff ratio reaches 1 + 2.6e-5 "
                   "near 14 GeV/c (MCEq numerical noise) > 1e-9; see test_cutoff_only_removes_flux_numerical")
def test_cutoff_only_removes_flux(calc):
    (with_cut,) = calc.spectra(11.2, [742.4])
    (no_cut,) = calc.spectra(None, [742.4])
    sel = (with_cut.p_GeVc > 0.5) & (with_cut.p_GeVc < 1e4)
    assert np.all(np.isfinite(with_cut.total[sel])) and np.all(with_cut.total[sel] > 0)
    assert np.all(with_cut.total[sel] <= no_cut.total[sel] * (1 + 1e-9))
    hi = (with_cut.p_GeVc >= 100) & (with_cut.p_GeVc < 1e4)
    assert np.all(with_cut.total[hi] / no_cut.total[hi] > 0.99)


# Added 2026-12-02 after the two xfail records above (LOG.md): tolerances justified explicitly, not tuned to a value.
@pytest.mark.slow
def test_muon_mass_matches_codata_to_mceq_rounding(calc):
    # MCEq stores the mass with 5 significant digits: rounding error <= 5e-6 GeV -> rel. <= 5e-5; use 1e-4
    for s in ("mu+", "mu-"):
        assert calc.mass_GeV[s] == pytest.approx(MUON_MASS_GeV, rel=1e-4)


@pytest.mark.slow
def test_cutoff_only_removes_flux_numerical(calc):
    # a cutoff cannot add particles; allow 1e-4 relative numerical noise (well below any effect discussed, >= 1e-3)
    (with_cut,) = calc.spectra(11.2, [742.4])
    (no_cut,) = calc.spectra(None, [742.4])
    sel = (with_cut.p_GeVc > 0.5) & (with_cut.p_GeVc < 1e4)
    assert np.all(with_cut.total[sel] <= no_cut.total[sel] * (1 + 1e-4))
    hi = (with_cut.p_GeVc >= 100) & (with_cut.p_GeVc < 1e4)
    assert np.all(with_cut.total[hi] / no_cut.total[hi] > 0.99)


def test_set_primary_options_keeps_matrix_settings():
    # no MCEq run needed: bypass __init__
    c = MuonFluxCalculator.__new__(MuonFluxCalculator)
    c.model = FluxModel()
    c.set_primary_options(primary="H3a", time_interval=None)
    assert c.model.primary == "H3a" and c.model.interaction_model == "SIBYLL23D"
    with pytest.raises(ValueError):
        c.set_primary_options(primary="H3a", time_interval=(199909, 199910))
    assert c.model.primary == "H3a" and c.model.time_interval is None


# --- Bin-averaged sharp cutoff (2026-12-02; docs/NOTES.md "Discretización del corte"). Tolerances fixed before coding.
def _edges():
    ek = np.geomspace(0.1, 1e4, 61)  # 10 bins/decade in kinetic energy per nucleon, like MCEq
    return ek + 0.9389  # total energy per nucleon (mean nucleon mass, rounded; only the test grid)


def test_bin_averaged_cutoff_limits():
    from flux.mceq_flux import BinAveragedCutoffPrimary
    m = FluxModel(time_interval=(199909, 199910))
    edges = _edges()
    w = BinAveragedCutoffPrimary(make_primary(m, 11.2), make_primary(m, None), edges)
    nocut = make_primary(m, None)
    centers = np.sqrt(edges[1:] * edges[:-1])
    _, p_w, n_w = w.p_and_n_flux(centers)
    _, p_0, n_0 = nocut.p_and_n_flux(centers)
    hi = centers > 200.0  # far above every per-nucleon threshold: untouched
    assert np.allclose(p_w[hi], p_0[hi], rtol=1e-12) and np.allclose(n_w[hi], n_0[hi], rtol=1e-12)
    assert np.all(p_w <= p_0 * (1 + 1e-12)) and np.all(p_w >= 0)
    lo = centers < 3.0  # below every per-nucleon threshold at 11.2 GV (A/Z <= ~2.2 -> E/A >= ~5 GeV)
    assert np.all(p_w[lo] == 0) and np.all(n_w[lo] == 0)


def test_bin_averaged_cutoff_is_continuous_in_rigidity():
    from flux.mceq_flux import BinAveragedCutoffPrimary
    m = FluxModel(time_interval=(199909, 199910))
    edges = _edges()
    centers = np.sqrt(edges[1:] * edges[:-1])
    nocut = make_primary(m, None)
    tot = []
    for R in np.arange(11.0, 13.001, 0.05):
        w = BinAveragedCutoffPrimary(make_primary(m, R), nocut, edges)
        _, p, n = w.p_and_n_flux(centers)
        tot.append(np.sum((p + n) * np.diff(edges)))
    tot = np.array(tot)
    steps = tot[1:] / tot[:-1]
    assert np.all(steps <= 1 + 1e-12)            # more cutoff never adds primaries
    assert np.all(steps > 1 - 0.01)              # no jump larger than 1 % per 0.05 GV


@pytest.mark.slow
def test_muon_flux_is_smooth_in_cutoff(calc):
    from flux.mceq_flux import integral_flux
    calc.set_primary_options("GSF2026.1", None)
    I = [integral_flux(calc.spectra(R, [742.4])[0], 1.0) for R in np.arange(11.9, 12.41, 0.1)]
    calc.set_primary_options("GSF2026.1", (199909, 199910))  # restore the fixture's model (review, minor 10)
    r = np.array(I[1:]) / np.array(I[:-1])
    assert np.all(r <= 1 + 1e-4) and np.all(r > 1 - 0.005)


def test_msis_at_site_sets_coordinates_and_clears_caches():
    from flux.mceq_flux import msis_at_site
    a = msis_at_site(lon_deg=-78.43, lat_deg=-0.198, month="July")
    assert a._msis.inp.g_lat.value == pytest.approx(-0.198) and a._msis.inp.g_long.value == pytest.approx(-78.43)
    assert a._msis.inp.lst.value == pytest.approx(a._msis.inp.sec.value / 3600 - 78.43 / 15)
    rho_site = a.get_density(2.8e5)
    b = msis_at_site(lon_deg=140.1, lat_deg=36.2, month="July")
    assert b.get_density(2.8e5) != pytest.approx(rho_site, rel=1e-6)   # the location matters
    a.set_theta(0.0)
    assert 500 < a.h2X(2.8e5) < 900


# --- Review of phase 3 (2026-12-02): tests added for the reviewer's points. Tolerances fixed before running.
class _ToyProtons:
    """Protons only, Phi = E^-2.7 per GeV (total energy per nucleon), optional sharp rigidity cutoff."""
    def __init__(self, R=None, m=0.93891872965):
        self.R, self.m = R, m

    def p_and_n_flux(self, E):
        E = np.atleast_1d(np.asarray(E, dtype=float))
        f = E ** -2.7
        if self.R:
            f = np.where(E >= np.hypot(self.R, self.m), f, 0.0)
        return np.ones_like(E), f, np.zeros_like(E)


def test_bin_average_factor_matches_analytic():
    from flux.mceq_flux import BinAveragedCutoffPrimary
    edges = np.array([10.0, 12.589254, 15.848932])
    w = BinAveragedCutoffPrimary(_ToyProtons(12.35), _ToyProtons(None), edges)
    Ec = np.hypot(12.35, 0.93891872965)
    lo, hi = edges[0], edges[1]
    exact = (hi ** -1.7 - Ec ** -1.7) / (hi ** -1.7 - lo ** -1.7)
    # midpoint rule on 256 log cells: threshold resolved to 1/256 of the bin -> <= 0.5 % on F
    assert w.f_p[0] == pytest.approx(exact, rel=5e-3)
    assert w.f_p[1] == 1.0


def test_bin_average_p_and_n_split_gsf():
    # at 11.2 GV, between the A/Z = 2 per-nucleon threshold and the proton threshold, neutrons (all bound in
    # nuclei) survive fully while protons are partially cut
    from flux.mceq_flux import BinAveragedCutoffPrimary
    m = FluxModel(time_interval=(199909, 199910))
    edges = np.geomspace(7.0, 11.0, 3)  # E per nucleon 7-11 GeV: above ~5.7 (A/Z=2) and below 11.24 (protons)
    w = BinAveragedCutoffPrimary(make_primary(m, 11.2), make_primary(m, None), edges)
    assert np.allclose(w.f_n, 1.0, rtol=1e-12)
    assert np.all(w.f_p < 1.0) and np.all(w.f_p > 0.0)


def test_edges_align_with_mceq_grid():
    # MCEq: e_tot = e_grid centre + mean nucleon mass (core.set_primary_model); our edges = e_bins + same mass
    import h5py
    from MCEq import config
    with h5py.File(config.data_dir / config.mceq_db_fname, "r") as f:
        attrs = dict(f["common"].attrs)
    m_avg = 0.93891872965
    edges = np.asarray(attrs["e_bins"], dtype=float) + m_avg
    e_tot = np.asarray(attrs["e_grid"], dtype=float) + m_avg
    idx = np.searchsorted(edges, e_tot, side="right") - 1
    assert len(e_tot) == len(edges) - 1 and np.array_equal(idx, np.arange(len(e_tot)))


class _StubRun:
    def __init__(self):
        self.int_grid, self.integration_path, self.reset = None, "cached", []

    def solve(self, int_grid):
        self.reset.append(self.integration_path is None)
        self.int_grid, self.integration_path = np.asarray(int_grid), "cached"


def test_integration_path_reset_on_new_grid_shape():
    from flux.mceq_flux import _reset_path_if_grid_changes
    run = _StubRun()
    for g in ([700.0, 750.0], [700.0, 750.0], [600.0, 700.0, 750.0], [700.0]):
        _reset_path_if_grid_changes(run, np.asarray(g))
        run.solve(g)
    assert run.reset == [False, False, True, True]


def test_integral_flux_rejects_bad_pmax():
    p = np.geomspace(0.1, 1e3, 100)
    spec = Spectrum(500.0, p, p**-2.7, p**-2.7)
    with pytest.raises(ValueError):
        integral_flux(spec, 1.0, 2e3)
    with pytest.raises(ValueError):
        integral_flux(spec, 1.0, 0.5)


@pytest.mark.slow
def test_mceq_primary_floor_hides_low_cutoffs(calc):
    # documents MCEq's config.minimal_primary_energy = 3 GeV/nucleon (review 2026-12-02): a 2 GV cutoff is below
    # the floor for every nucleus, so it gives the same muon flux as "no cutoff"
    (a,) = calc.spectra(None, [742.4])
    (b,) = calc.spectra(2.0, [742.4])
    sel = (a.p_GeVc > 0.3) & (a.p_GeVc < 1e3)
    assert np.allclose(a.total[sel], b.total[sel], rtol=1e-6)


def test_set_theta_updates_run_and_model():
    class R:
        def set_theta_deg(self, z):
            self.z = z
    c = MuonFluxCalculator.__new__(MuonFluxCalculator)
    c.model, c.run = FluxModel(), R()
    c.set_theta(45.0)
    assert c.run.z == 45.0 and c.model.theta_deg == 45.0
    with pytest.raises(ValueError):
        c.set_theta(95.0)


@pytest.mark.slow
def test_cutoff_n_sub_attribute_is_used(calc):
    # convergence parameter must reach the primary (review follow-up 2026-12-02)
    calc.cutoff_n_sub = 64
    calc.spectra(12.35, [742.4])
    assert calc.run.pmodel.f_p is not None and "PrimaryFlux" in calc.run.pmodel.__class__.__bases__[0].__name__
    calc.cutoff_n_sub = 256


@pytest.mark.slow
def test_slant_depth_flat_atmosphere_limit(calc):
    """Review 2026-12-02 (minor 6): set_theta must give the slant depth X(h, Z). At Z = 30 deg the flat-atmosphere
    limit X(h, 0)/cos Z holds to O(tan^2 Z * H / R_E) ~ 1e-3 (H ~ 8 km); tolerance 1 % fixed from that estimate.
    Transparency: the reviewer had already computed MCEq's value (898.33 g/cm2 at 2320 m) before this test was written."""
    X0 = calc.depth_at_altitude_gcm2(2320.0)
    try:
        calc.set_theta(30.0)
        X30 = calc.depth_at_altitude_gcm2(2320.0)
    finally:
        calc.set_theta(0.0)
    assert X30 == pytest.approx(X0 / np.cos(np.radians(30.0)), rel=1e-2)
    assert calc.depth_at_altitude_gcm2(2320.0) == pytest.approx(X0, rel=1e-9)


# --- External audit 2026-12-07 (mutations M16, M19): fast tests of paths only the slow suite reached.
class _SpectraRun:
    """Stand-in for MCEqRun with the attributes MuonFluxCalculator.spectra() uses; records the primary it receives."""
    class _Particle:
        mass = 0.93891872965

    def __init__(self):
        from types import SimpleNamespace
        self.density_model = SimpleNamespace(max_X=1000.0)
        self.pman = {(2212, 0): self._Particle, (2112, 0): self._Particle}
        self.e_bins = np.geomspace(0.1, 1e4, 51)
        self.e_grid = np.sqrt(self.e_bins[1:] * self.e_bins[:-1])
        self.primary = self.grid_sol = None

    def set_primary_model(self, primary):
        self.primary = primary

    def solve(self, int_grid):
        self.grid_sol = list(int_grid)

    def get_solution(self, name, grid_idx, return_as):
        return np.ones_like(self.e_grid)


@pytest.mark.parametrize("cutoff_GV", [None, 12.35])
def test_spectra_passes_the_cutoff_to_the_primary(cutoff_GV):
    c = MuonFluxCalculator.__new__(MuonFluxCalculator)
    c.model, c.run = FluxModel(primary="H3a"), _SpectraRun()
    c.mass_GeV = {"mu+": MUON_MASS_GeV, "mu-": MUON_MASS_GeV}
    (spec,) = c.spectra(cutoff_GV, [742.4])
    assert spec.meta["cutoff_GV"] == cutoff_GV
    E = np.array([3.0, 100.0])            # total energy per nucleon; 3 GeV is below 12.35 GV for p up to Fe
    got = np.asarray(c.run.primary.p_and_n_flux(E)[1:])
    free = np.asarray(make_primary(c.model, None).p_and_n_flux(E)[1:])
    assert np.allclose(got[:, 1], free[:, 1], rtol=1e-12) and np.all(free > 0)
    if cutoff_GV:
        assert np.all(got[:, 0] == 0.0)
    else:
        assert np.allclose(got[:, 0], free[:, 0], rtol=1e-12)


def test_msis_at_site_ignores_a_density_cached_at_the_named_location(monkeypatch):
    """The wrapper returns its cached output when asked again for the same altitude. If the atmosphere was queried at the
    named location before it is moved, msis_at_site must not serve that density at the site."""
    import MCEq.geometry.density_profiles as dp
    from flux.mceq_flux import msis_at_site
    h_cm = 2.8e5
    site = dict(lon_deg=-78.43, lat_deg=-0.198, month="July")
    rho_site = msis_at_site(**site).get_density(h_cm)
    rho_named = {}

    class Queried(dp.MSIS00Atmosphere):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            rho_named["value"] = self.get_density(h_cm)       # fills the cache at the named location

    monkeypatch.setattr(dp, "MSIS00Atmosphere", Queried)
    rho = msis_at_site(**site).get_density(h_cm)
    assert rho_named["value"] != pytest.approx(rho_site, rel=1e-6)      # the stale value is distinguishable
    assert rho == pytest.approx(rho_site, rel=1e-12)
