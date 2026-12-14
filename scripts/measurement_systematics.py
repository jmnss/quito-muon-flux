"""How alignment and pressure errors of a tilted two-arm muon measurement leak into A_NS and A_EW (T10-T12 of docs/plan.md).

From existing flux_directions.py maps I(Z, Az) (no new physics; point directions, no telescope acceptance, no building).
Conventions: A_NS = (S - N)/(S + N), A_EW = (W - E)/(W + E); Az geographic, clockwise from north.
- Floor tilt eps: the telescope is turned by 180 deg on a floor tilted by eps, so the second arm (S or W) is seen at Z - eps and
  the first (N or E) at Z + eps.
- Azimuth error delta: both arms point delta clockwise of the intended direction.
- Pressure: the arms alternate in equal blocks; each pressure wave contributes its worst phase, I changes by beta per hPa.
- Dispersion: 99 % interval of var/mean of n Poisson blocks of one orientation (chi2 with n - 1 degrees of freedom).
- --model LABEL IGRF_RUN DIPOLE_RUN (repeat): A_NS and A_EW per MCEq model; min-max over models, not a confidence interval.
Writes runs/<id>/{systematics.csv, pressure.csv, models.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import cmath
import csv
import datetime
import importlib.util
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

ARMS = {"NS": (0.0, 180.0), "EW": (90.0, 270.0)}   # (first, second) arm azimuths; A = (second - first)/(sum)


class DirectionMap:
    """I(Z, Az): trigonometric interpolation of I in azimuth on every zenith row, then ln I linear in ln cos Z.

    Above the last row the last segment is extrapolated (used only for tilts of a fraction of a degree)."""

    def __init__(self, Z_deg, Az_deg, I):
        self.Z, self.Az, self.I = (np.asarray(v, float) for v in (Z_deg, Az_deg, I))
        n = self.Az.size
        if n % 2 or not np.allclose(self.Az, np.arange(n) * 360.0 / n):
            raise ValueError("azimuths must be an even number of equally spaced values from 0")
        self._c = np.fft.rfft(self.I, axis=1) / n
        self._w = np.full(n // 2 + 1, 2.0)
        self._w[[0, -1]] = 1.0                      # constant and Nyquist terms appear once
        self._x = np.log(np.cos(np.radians(self.Z)))

    def rows(self, Az_deg):
        """Intensity of every zenith row at azimuth Az_deg."""
        k = np.arange(self._w.size)
        return np.real(self._c @ (self._w * np.exp(1j * k * math.radians(Az_deg))))

    def _segment_slopes(self, Az_deg):
        return np.diff(np.log(self.rows(Az_deg))) / np.diff(self._x)   # d ln I / d ln cos Z per segment

    def __call__(self, Z_deg, Az_deg):
        j = int(np.clip(np.searchsorted(self.Z, Z_deg, side="right") - 1, 0, self.Z.size - 2))
        x = math.log(math.cos(math.radians(Z_deg)))
        lnI = math.log(self.rows(Az_deg)[j]) + self._segment_slopes(Az_deg)[j] * (x - self._x[j])
        return math.exp(lnI)

    def zenith_slope_per_deg(self, Z_deg, Az_deg):
        """(below, above) d ln I/dZ per degree at the zenith row Z_deg; nan where there is no segment."""
        i = int(np.flatnonzero(np.isclose(self.Z, Z_deg))[0])
        s = self._segment_slopes(Az_deg)
        f = -math.tan(math.radians(Z_deg)) * math.pi / 180.0   # d ln cos Z / dZ per degree
        return (s[i - 1] * f if i > 0 else math.nan, s[i] * f if i < s.size else math.nan)


def _asym(first, second):
    return (second - first) / (second + first)


def asymmetry(m, Z_deg, pair):
    a1, a2 = ARMS[pair]
    return _asym(m(Z_deg, a1), m(Z_deg, a2))


def shift_from_floor_tilt(m, Z_deg, pair, eps_deg):
    a1, a2 = ARMS[pair]
    return _asym(m(Z_deg + eps_deg, a1), m(Z_deg - eps_deg, a2)) - asymmetry(m, Z_deg, pair)


def shift_from_azimuth_error(m, Z_deg, pair, delta_deg):
    a1, a2 = ARMS[pair]
    return _asym(m(Z_deg, a1 + delta_deg), m(Z_deg, a2 + delta_deg)) - asymmetry(m, Z_deg, pair)


def worst_pressure_difference_hPa(waves, block_h, days):
    """Largest |mean P(second arm) - mean P(first arm)| over the phases of ``waves`` [(amplitude_hPa, period_h), ...].

    Blocks of block_h alternate first, second, first, ... for ``days`` days; exact integrals of each wave."""
    n_pairs = days * 24.0 / (2.0 * block_h)
    if abs(n_pairs - round(n_pairs)) > 1e-9 or round(n_pairs) < 1:
        raise ValueError("block_h must give a whole number of block pairs")
    total = 0.0
    for amp, period in waves:
        w = 2.0 * math.pi / period
        acc = 0.0 + 0.0j
        for b in range(2 * round(n_pairs)):
            integral = (cmath.exp(1j * w * (b + 1) * block_h) - cmath.exp(1j * w * b * block_h)) / (1j * w)
            acc += integral if b % 2 else -integral
        total += amp * abs(acc) / (round(n_pairs) * block_h)
    return total


def shift_from_pressure(beta_pct_per_hPa, dP_hPa):
    """|shift of A| for relative rate difference beta dP between the arms: A moves by half of it (small A)."""
    return abs(beta_pct_per_hPa) / 100.0 * dP_hPa / 2.0


def tolerance_for(response, budget, max_deg=20.0):
    """Smallest error size (deg) at which the worse of response(+e), response(-e) reaches ``budget`` (inf if not by
    ``max_deg``). Root search, not a linear extrapolation: an error can enter only at second order."""
    excess = lambda e: max(abs(response(e)), abs(response(-e))) - budget   # noqa: E731
    lo, hi = 0.0, 1e-3
    while excess(hi) < 0:
        if hi >= max_deg:
            return math.inf
        lo, hi = hi, min(2 * hi, max_deg)
    return float(brentq(excess, lo, hi, xtol=1e-12, rtol=1e-12))


def dispersion_interval(n_blocks, alpha=0.01):
    """Two-sided (1 - alpha) interval of var/mean for n Poisson blocks: chi2(n-1)/(n-1), no fitted corrections."""
    k = n_blocks - 1
    return float(chi2.ppf(alpha / 2, k) / k), float(chi2.ppf(1 - alpha / 2, k) / k)


def declination_deg(site_key, epoch):
    """IGRF declination (deg, east positive) at the site and decimal year, from ppigrf."""
    import ppigrf
    from cutoff.sites import load_site
    s = load_site(site_key)
    y = int(epoch)
    t0, t1 = datetime.datetime(y, 1, 1), datetime.datetime(y + 1, 1, 1)
    Be, Bn, _ = ppigrf.igrf(s.lon_deg, s.lat_deg, s.alt_m / 1000.0, t0 + (epoch - y) * (t1 - t0))
    return math.degrees(math.atan2(float(np.ravel(Be)[0]), float(np.ravel(Bn)[0])))


def _run_model(run_dir):
    """(interaction, primary) of a flux run, from its manifest (same check as model_spread_asymmetry.py)."""
    spec = importlib.util.spec_from_file_location("model_spread_asymmetry",
                                                  Path(__file__).with_name("model_spread_asymmetry.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.run_model(run_dir)


def model_rows(models, column, zeniths):
    """A_NS and A_EW (IGRF, dipole, difference; %) for every (label, igrf_run, dipole_run)."""
    out = []
    for label, ri, rd in models:
        mi, md = _run_model(ri), _run_model(rd)
        if not mi == md or label != f"{mi[0]}+{mi[1]}":
            raise ValueError(f"label {label!r} does not match the manifests ({mi}, {md})")
        a, b = read_map(Path(ri) / "directions.csv", column), read_map(Path(rd) / "directions.csv", column)
        out += [{"model": label, "pair": pair, "zenith_deg": z, "A_igrf_pct": 100 * asymmetry(a, z, pair),
                 "A_dipole_pct": 100 * asymmetry(b, z, pair),
                 "A_igrf_minus_dipole_pct": 100 * (asymmetry(a, z, pair) - asymmetry(b, z, pair))}
                for pair in ARMS for z in zeniths]
    return out


def read_map(path, column):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    Zs = sorted({float(r["zenith_deg"]) for r in rows})
    Azs = sorted({float(r["azimuth_deg"]) for r in rows if float(r["zenith_deg"]) > 0})
    grid = np.full((len(Zs), len(Azs)), np.nan)
    for r in rows:
        z = float(r["zenith_deg"])
        grid[Zs.index(z), slice(None) if z == 0 else Azs.index(float(r["azimuth_deg"]))] = float(r[column])
    if np.isnan(grid).any():
        raise ValueError(f"{path}: incomplete direction grid")
    return DirectionMap(Zs, Azs, grid)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--flux-igrf", required=True)
    ap.add_argument("--flux-dipole", required=True)
    ap.add_argument("--column", default="I_gt1")
    ap.add_argument("--zenith", type=float, nargs="+", default=[30.0, 45.0, 60.0])
    ap.add_argument("--budget", type=float, default=0.001, help="allowed shift of A per source (fraction)")
    ap.add_argument("--beta", type=float, nargs="+", default=[-0.10, -0.16], help="barometric coefficients, %%/hPa")
    ap.add_argument("--tides", type=float, nargs="+", default=[1.2, 12.0, 1.8, 24.0], help="amplitude_hPa period_h ...")
    ap.add_argument("--block-h", type=float, nargs="+", default=[1.0, 2.0, 3.0, 6.0, 12.0])
    ap.add_argument("--model", nargs=3, action="append", default=[], metavar=("LABEL", "IGRF_RUN", "DIPOLE_RUN"))
    ap.add_argument("--blocks", type=int, nargs="+", default=[15, 35, 139], help="blocks per orientation")
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--topic", default="measurement-systematics")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    if len(args.tides) % 2:
        ap.error("--tides needs amplitude/period pairs")
    t0 = time.perf_counter()
    mrows = model_rows(args.model, args.column, args.zenith)
    decl = declination_deg(args.site, args.epoch)
    from provenance import git_state, make_run_id, write_manifest
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=False)
    start_state = git_state(exclude=run_dir)
    m, d = read_map(args.flux_igrf, args.column), read_map(args.flux_dipole, args.column)
    rows = []
    for pair in ARMS:
        for z in args.zenith:
            b1, u1 = m.zenith_slope_per_deg(z, ARMS[pair][0])
            b2, u2 = m.zenith_slope_per_deg(z, ARMS[pair][1])
            tilt = lambda e: shift_from_floor_tilt(m, z, pair, e)        # noqa: E731
            azim = lambda e: shift_from_azimuth_error(m, z, pair, e)     # noqa: E731
            rows.append({"pair": pair, "zenith_deg": z, "A_igrf_pct": 100 * asymmetry(m, z, pair),
                         "A_dipole_pct": 100 * asymmetry(d, z, pair),
                         "A_igrf_minus_dipole_pct": 100 * (asymmetry(m, z, pair) - asymmetry(d, z, pair)),
                         "slope_below_pct_per_deg": 100 * (b1 + b2) / 2, "slope_above_pct_per_deg": 100 * (u1 + u2) / 2,
                         "tilt_shift_pct_per_deg": 100 * (tilt(0.01) - tilt(-0.01)) / 0.02,
                         "azimuth_shift_pct_per_deg": 100 * (azim(0.01) - azim(-0.01)) / 0.02,
                         "tilt_tolerance_deg": tolerance_for(tilt, args.budget),
                         "azimuth_tolerance_deg": tolerance_for(azim, args.budget)})
    waves = list(zip(args.tides[::2], args.tides[1::2]))
    prows = []
    for T in args.block_h:
        dP = worst_pressure_difference_hPa(waves, T, 1)
        prows.append({"block_h": T, "worst_dP_hPa": dP,
                      **{f"shift_pct_beta{b:g}": 100 * shift_from_pressure(b, dP) for b in args.beta}})
    outputs = [("systematics.csv", rows), ("pressure.csv", prows)] + ([("models.csv", mrows)] if mrows else [])
    for name, rr in outputs:
        with open(run_dir / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0]))
            w.writeheader()
            w.writerows(rr)
    L = [f"# Alignment and pressure leakage into the asymmetries ({args.column})", "",
         f"Run `{run_dir.name}`. Point directions, no acceptance, no building. Tolerance = error giving a shift of"
         f" {100*args.budget:g} % (absolute) in A.", "",
         "| pair | Z | A IGRF (%) | A dipole (%) | IGRF − dipole (%) | dlnI/dZ below / above (%/deg) | tilt (%/deg) |"
         " azimuth (%/deg) | tilt tol. (deg) | azimuth tol. (deg) |", "|---|---|---|---|---|---|---|---|---|---|"]
    L += [f"| {r['pair']} | {r['zenith_deg']:g} | {r['A_igrf_pct']:+.2f} | {r['A_dipole_pct']:+.2f} |"
          f" {r['A_igrf_minus_dipole_pct']:+.2f} | {r['slope_below_pct_per_deg']:.2f} / {r['slope_above_pct_per_deg']:.2f} |"
          f" {r['tilt_shift_pct_per_deg']:+.2f} | {r['azimuth_shift_pct_per_deg']:+.3f} | {r['tilt_tolerance_deg']:.3f} |"
          f" {r['azimuth_tolerance_deg']:.2f} |" for r in rows]
    L += ["", f"Pressure, worst phase of waves (amplitude hPa, period h) {waves}, whole days:", "",
          "| block (h) | worst dP (hPa) | " + " | ".join(f"shift, beta {b:g} %/hPa (%)" for b in args.beta) + " |",
          "|---|---|" + "---|" * len(args.beta)]
    L += [f"| {r['block_h']:g} | {r['worst_dP_hPa']:.3f} | "
          + " | ".join(f"{r[f'shift_pct_beta{b:g}']:.3f}" for b in args.beta) + " |" for r in prows]
    L += ["", f"Declination (IGRF, {args.site}, {args.epoch:g}): {decl:.2f} deg. Shift of A if magnetic north is taken as"
          " geographic north:", "", "| pair | Z | shift (%) |", "|---|---|---|"]
    L += [f"| {p} | {z:g} | {100 * shift_from_azimuth_error(m, z, p, decl):+.2f} |" for p in ARMS for z in args.zenith]
    L += ["", "var/mean of n Poisson blocks of one orientation, 99 % two-sided interval:", "", "| n | low | high |", "|---|---|---|"]
    L += ["| {} | {:.3f} | {:.3f} |".format(n, *dispersion_interval(n)) for n in args.blocks]
    if mrows:
        L += ["", f"Over {len(args.model)} models, min–max (not a confidence interval):", "",
              "| pair | Z | A IGRF (%) | A dipole (%) | IGRF − dipole (%) |", "|---|---|---|---|---|"]
        for p in ARMS:
            for z in args.zenith:
                sel = [r for r in mrows if (r["pair"], r["zenith_deg"]) == (p, z)]
                L.append(f"| {p} | {z:g} | " + " | ".join(
                    f"{min(r[q] for r in sel):+.2f} to {max(r[q] for r in sel):+.2f}"
                    for q in ("A_igrf_pct", "A_dipole_pct", "A_igrf_minus_dipole_pct")) + " |")
    inputs = list(dict.fromkeys([Path(args.flux_igrf), Path(args.flux_dipole)]
                                + [Path(r) / "directions.csv" for _, ri, rd in args.model for r in (ri, rd)]))
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"conventions": "A_NS=(S-N)/(S+N), A_EW=(W-E)/(W+E), Az geographic clockwise from north",
                            "site": args.site, "epoch": args.epoch, "declination_deg": decl,
                            "not_modelled": "acceptance, building, efficiency drift, muon bending, temperature effect"},
                   outputs=[n for n, _ in outputs] + ["summary.md"],
                   inputs=inputs, wall_time_s=time.perf_counter() - t0,
                   start_state=start_state, notes="Sensitivity estimate only; no detector data are read.")
    return run_dir


if __name__ == "__main__":
    print(main())
