"""T18: first-order estimate of the shift of A_NS and A_EW by muon bending inside the atmosphere (flux.bending).

Inputs: a flux_directions.py run (directions.csv: I_gt1 map and R_C per direction), the site's IGRF field (ppigrf),
MCEq (baseline model) for the ground muon spectra per charge, the muon stopping power and the vertical depth profile.
Production altitude is scanned (--h-prod-km, above sea level). Not modelled: multiple scattering, the spread of
production altitudes, field variation along the path, Earth curvature. Writes runs/<id>/{bending.csv, summary.md,
manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import importlib.util
import sys
import time
from pathlib import Path

import numpy as np


def _ms():
    spec = importlib.util.spec_from_file_location("ms", Path(__file__).with_name("measurement_systematics.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def linear_shift_pct(slope_per_rad, g, charges):
    """First-order shift of A (absolute, %): 100 s g (f+ d+ - f- d-), with s = -d ln I/dZ (per rad), g = (u × B)·∂u/∂Z of
    the first arm and charges {q: (fraction, d_q)}. This is the reported estimator (audit 2026-12-09, R1-C1/R1-G2: the
    map evaluated at Z - δ on both sides of an interior node mixed the two segment slopes)."""
    return 100.0 * slope_per_rad * g * (charges[+1][0] * charges[+1][1] - charges[-1][0] * charges[-1][1])


def depth_and_loss(calc, h_max_m, n=3001):
    """MCEq's vertical depth profile Xv(h_m) (g/cm²; density_model.h2X takes cm) and muon stopping power dEdX(E_GeV)
    (GeV cm²/g, magnitude of pman['mu+'].dEdX on the kinetic-energy grid), plus the muon mass (GeV)."""
    h_grid = np.linspace(0.0, h_max_m, n)
    Xv_grid = np.array([float(calc.run.density_model.h2X(h * 100.0)) for h in h_grid])
    m_mu = calc.mass_GeV["mu+"]
    Ek = np.asarray(calc.run._energy_grid.c, float)
    loss = np.abs(np.asarray(calc.run.pman["mu+"].dEdX, float))
    Xv = lambda h_m: float(np.interp(h_m, h_grid, Xv_grid))   # noqa: E731
    dEdX = lambda E: float(np.exp(np.interp(np.log(max(E - m_mu, Ek[0])), np.log(Ek), np.log(loss))))   # noqa: E731
    return Xv, dEdX, m_mu


def transport_weights_text(weights_run):
    """Ranges of c_decay and c_loss of a bending_path_weights.py run, with its id, for the summary (no literals)."""
    with open(Path(weights_run) / "weights.csv") as fh:
        rows = list(csv.DictReader(fh))
    need = {"zenith_deg", "h_prod_km", "p_ground_GeVc", "c_decay", "c_loss"}
    if not rows:
        raise ValueError(f"{weights_run}/weights.csv has no rows")
    if need - set(rows[0]):
        raise ValueError(f"{weights_run}/weights.csv: missing columns {sorted(need - set(rows[0]))}")
    rng = lambda k: f"{min(float(r[k]) for r in rows):.2f}–{max(float(r[k]) for r in rows):.2f}"   # noqa: E731
    span = lambda k: f"{min(float(r[k]) for r in rows):g}–{max(float(r[k]) for r in rows):g}"   # noqa: E731
    return (f"c_decay {rng('c_decay')}, c_loss {rng('c_loss')} at Z {span('zenith_deg')}°, h_prod "
            f"{span('h_prod_km')} km, p {span('p_ground_GeVc')} GeV/c: run {Path(weights_run).resolve().name}")


def slope_rad(imap, Z, arms, h=0.01):
    """-d ln I / dZ (per radian), central difference, mean of the two arms (first-order estimate)."""
    s = [-(np.log(imap(Z + h, a)) - np.log(imap(Z - h, a))) / np.radians(2 * h) for a in arms]
    return float(np.mean(s))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--flux-run", required=True, help="flux_directions.py run dir (IGRF cutoffs)")
    ap.add_argument("--zenith", type=float, nargs="+", default=[30.0, 45.0, 60.0])
    ap.add_argument("--h-prod-km", type=float, nargs="+", default=[10.0, 15.0, 20.0])
    ap.add_argument("--p-min", type=float, default=1.0, help="GeV/c, threshold of I_gt1")
    ap.add_argument("--weights-run", default=None,
                    help="bending_path_weights.py run quoted in the summary (transport weights); omitted: not quoted")
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--topic", default="muon-bending-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    if abs(args.p_min - 1.0) > 1e-12:
        ap.error("--p-min must be 1.0: the intensity map is the I_gt1 column of directions.csv (p > 1 GeV/c)")
    weights_text = transport_weights_text(args.weights_run) if args.weights_run else None   # fail before MCEq
    t0 = time.perf_counter()
    import ppigrf
    from cutoff.sites import load_site
    from flux import bending as bd
    from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
    from provenance import git_state, make_run_id, write_manifest

    site = load_site(args.site)
    y = int(args.epoch)
    when = datetime.datetime(y, 1, 1) + (args.epoch - y) * (datetime.datetime(y + 1, 1, 1) - datetime.datetime(y, 1, 1))
    Be, Bn, Bu = (float(np.ravel(v)[0]) * 1e-9 for v in ppigrf.igrf(site.lon_deg, site.lat_deg, site.alt_m / 1e3, when))
    B = np.array([Be, Bn, Bu])
    imap = _ms().read_map(Path(args.flux_run) / "directions.csv", "I_gt1")
    rc = {(float(r["zenith_deg"]), float(r["azimuth_deg"])): float(r["R_C_GV"])
          for r in csv.DictReader(open(Path(args.flux_run) / "directions.csv"))}

    model = FluxModel()
    calc = MuonFluxCalculator(model)
    calc.set_theta(0.0)
    Xv, dEdX, m_mu = depth_and_loss(calc, 1000.0 * max(args.h_prod_km) + 1000.0)
    Z_last = float(max(imap.Z))

    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    rows = []
    for Z in args.zenith:
        calc.set_theta(Z)
        R = float(np.mean([rc[(Z, a)] for a in (0.0, 90.0, 180.0, 270.0)]))
        X_site = calc.depth_at_altitude_gcm2(site.alt_m)
        sp = calc.spectra(R, [X_site])[0]
        frac = {+1: integral_flux(sp, args.p_min, which="mup"), -1: integral_flux(sp, args.p_min, which="mum")}
        tot = frac[+1] + frac[-1]
        i0 = int(np.searchsorted(sp.p_GeVc, args.p_min, side="right")) - 1   # last node at or below p_min
        sel = (np.arange(sp.p_GeVc.size) >= i0) & (sp.p_GeVc <= 1e3)
        pg = sp.p_GeVc[sel]
        for h in args.h_prod_km:
            J = np.array([bd.path_integral_m_per_GeV(p, Z, 1000.0 * h, site.alt_m, Xv, dEdX, mass_GeV=m_mu, n=800)
                          for p in pg])
            d = {q: bd.K_GEV_PER_T_M * bd.weighted_mean(pg, w[sel], J, args.p_min)
                 for q, w in ((+1, sp.mup), (-1, sp.mum))}
            charges = {q: (frac[q] / tot, d[q]) for q in (+1, -1)}
            for pair in ("NS", "EW"):
                g = bd.zenith_rate_factor(Z, bd.ARMS[pair][0], B)
                rows.append({"zenith_deg": Z, "h_prod_km": h, "pair": pair, "R_C_mean_GV": R,
                             "f_plus": frac[+1] / tot, "deflection_plus_deg": np.degrees(d[+1] * g),
                             "deflection_minus_deg": -np.degrees(d[-1] * g),
                             "slope_per_deg_pct": 100 * np.radians(1.0) * slope_rad(imap, Z, bd.ARMS[pair]),
                             "slope_one_sided": Z >= Z_last,
                             "shift_pct": linear_shift_pct(slope_rad(imap, Z, bd.ARMS[pair]), g, charges)})
    with open(run_dir / "bending.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    L = [f"# Muon bending in the atmosphere: shift of the asymmetries ({args.topic})", "",
         f"Run `{run_dir.name}`. Site {args.site}, B (east, north, up) = {np.round(B * 1e9, 0).tolist()} nT (IGRF, "
         f"{args.epoch:g}). Baseline MCEq {model.interaction_model}+{model.primary}, p > {args.p_min} GeV/c. "
         "Deflection = spectrum-weighted mean in the first arm of the pair (S for NS, W for EW); positive = zenith grows "
         "on the way down. Shift of A (absolute) = 100 s g (f+ d+ − f− d−), first order, with s = −d ln I/dZ the central "
         "slope of the map (one-sided at the last zenith node of the map, flagged). Upper estimate: it gives the whole "
         "zenith dependence of I the full deflection δ, as if the muon had flown straight at Z − δ; along the real path the "
         "zenith goes from Z − δ (production) to Z (ground), so the transport part (decay, energy loss) enters with a "
         "weight below 1 ("
         + (weights_text or "see scripts/bending_path_weights.py")
         + "). The "
         "split of the slope between production and transport is not computed. Estimate; no verdict.", "",
         "| Z | h_prod (km) | pair | f(mu+) | defl. mu+ (deg) | defl. mu- (deg) | slope (%/deg) | shift of A (%) |",
         "|---|---|---|---|---|---|---|---|"]
    L += [f"| {r['zenith_deg']:g}{' (one-sided slope)' if r['slope_one_sided'] else ''} | {r['h_prod_km']:g} | "
          f"{r['pair']} | {r['f_plus']:.3f} | {r['deflection_plus_deg']:+.2f} | {r['deflection_minus_deg']:+.2f} | "
          f"{r['slope_per_deg_pct']:.2f} | {r['shift_pct']:+.2f} |" for r in rows]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics={"model": model.as_dict(), "B_enu_T": B.tolist(), "site": args.site, "epoch": args.epoch,
                            "definitions": "src/flux/bending.py docstring; estimator = linear_shift_pct (first order, "
                            "central slope)", "not_modelled":
                            "multiple scattering, production-altitude distribution, field variation, Earth curvature, "
                            "zenith change along the path (upper estimate for the transport part)"},
                   outputs=["bending.csv", "summary.md"], inputs=[Path(args.flux_run) / "directions.csv"]
                   + ([Path(args.weights_run) / "weights.csv"] if args.weights_run else []),
                   wall_time_s=time.perf_counter() - t0, start_state=start_state,
                   notes="T18 estimate; docs/NOTES.md 2026-12-09.")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
