"""Phase 3 results: vertical muon flux at the Andean sites with MCEq (baseline + sensitivities + altitude x cutoff map).

Writes runs/<run_id>/{sites.csv, decomposition.csv, sensitivity.csv, map.csv, spectra_sites.csv, summary.md, manifest.json}.
Baseline (docs/NOTES.md, "Fase 3"): SIBYLL23D, GSF 2026.1 with the solar-cycle-24 average modulation, CORSIKA BK_USStd,
theta 0, sharp per-nucleus cutoff R_C (our tracer, IGRF-14, --epoch), observation depth X(h) of the model atmosphere.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.sites import load_site, resolve_sites_path
from flux.inputs import gsf_phi_table, month_interval, phi_extreme_months, read_site_cutoffs
from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux, msis_at_site
from provenance import git_state, make_run_id, write_manifest

P_MINS = (0.3, 0.5, 1.0, 2.0)          # GeV/c; validated range starts at 1.0 (phase-3 gate); lower ones are extrapolations
MAP_ALTS_M = np.arange(0.0, 5501.0, 250.0)
# 0.0 = no geomagnetic cutoff, i.e. only MCEq's primary floor (config.minimal_primary_energy = 3 GeV/nucleon total
# energy: ~2.8 GV for protons, ~5.6 GV for A/Z = 2); cutoffs below ~6 GV are not resolved, so the map starts at 6 GV.
MAP_CUTS_GV = (0.0, 6.0, 8.0, 10.0, 11.0, 12.0, 12.35, 13.0, 14.0, 15.0, 17.0)


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def site_quantities(spec):
    q = {f"I_gt{p:g}": integral_flux(spec, p) for p in P_MINS}
    q["charge_ratio_1_10"] = integral_flux(spec, 1.0, 10.0, "mup") / integral_flux(spec, 1.0, 10.0, "mum")
    return q


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cutoffs", default="runs/20261201-0131_sites-igrf14_0cbbaec/cutoffs.csv")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--reference-site", default="usfq_cumbaya")
    ap.add_argument("--no-sensitivity", action="store_true")
    ap.add_argument("--no-map", action="store_true")
    ap.add_argument("--topic", default="flux-sites")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    rc = read_site_cutoffs(args.cutoffs, args.epoch)
    sites = {k: load_site(k) for k in rc}
    base = MuonFluxCalculator(FluxModel())  # SIBYLL23D, GSF2026.1, SC24 average, BK_USStd
    X = {k: base.depth_at_altitude_gcm2(s.alt_m) for k, s in sites.items()}

    def run_sites(calc, cut_of=lambda k: rc[k], X_of=lambda k: X[k]):
        """One solve per distinct cutoff; returns {site: Spectrum}."""
        out = {}
        by_cut = {}
        for k in sites:
            by_cut.setdefault(cut_of(k), []).append(k)
        for cut, ks in by_cut.items():
            depths = sorted({X_of(k) for k in ks})
            specs = {s.depth_gcm2: s for s in calc.spectra(cut or None, depths)}
            for k in ks:
                out[k] = specs[float(sorted(depths)[depths.index(X_of(k))])]
        return out

    # 1. baseline per site, with and without cutoff
    sp = run_sites(base)
    sp_nocut = run_sites(base, cut_of=lambda k: 0.0)
    rows, spec_rows = [], []
    for k, s in sites.items():
        q, q0 = site_quantities(sp[k]), site_quantities(sp_nocut[k])
        rows.append(dict(site=k, lat_deg=s.lat_deg, lon_deg=s.lon_deg, alt_m=s.alt_m, X_gcm2=X[k], R_C_GV=rc[k],
                         **q, **{f"cutoff_factor_gt{p:g}": q[f"I_gt{p:g}"] / q0[f"I_gt{p:g}"] for p in P_MINS}))
        sel = (sp[k].p_GeVc > 0.3) & (sp[k].p_GeVc < 2e3)
        spec_rows += [dict(site=k, X_gcm2=X[k], p_GeVc=p, mup=a, mum=b)
                      for p, a, b in zip(sp[k].p_GeVc[sel], sp[k].mup[sel], sp[k].mum[sel])]
    write_csv(run_dir / "sites.csv", rows)
    write_csv(run_dir / "spectra_sites.csv", spec_rows)
    print("baseline done", file=sys.stderr)

    # 2. decomposition relative to the reference site: altitude only, cutoff only, both
    ref = args.reference_site
    sp_alt = run_sites(base, cut_of=lambda k: rc[ref])            # site altitude, reference cutoff
    sp_cut = run_sites(base, X_of=lambda k: X[ref])               # reference altitude, site cutoff
    I_ref = integral_flux(sp[ref], 1.0)
    dec = [dict(site=k, ratio_total=integral_flux(sp[k], 1.0) / I_ref,
                ratio_altitude_only=integral_flux(sp_alt[k], 1.0) / I_ref,
                ratio_cutoff_only=integral_flux(sp_cut[k], 1.0) / I_ref) for k in sites]
    write_csv(run_dir / "decomposition.csv", dec)
    print("decomposition done", file=sys.stderr)

    # 3. sensitivities (ratio to baseline, I(>1 GeV/c)) -- reported, never used to pick a model
    sens = []
    if not args.no_sensitivity:
        tab = gsf_phi_table("2026.1")
        (y0, m0, phi0), (y1, m1, phi1) = phi_extreme_months(tab, 2015, 2025)
        prim_variants = [("H3a", "H3a", None), (f"GSF_phimin_{y0}{m0:02d}_{phi0:.0f}MV", "GSF2026.1", month_interval(y0, m0)),
                         (f"GSF_phimax_{y1}{m1:02d}_{phi1:.0f}MV", "GSF2026.1", month_interval(y1, m1))]
        for name, prim, ti in prim_variants:
            base.set_primary_options(prim, ti)
            v = run_sites(base)
            sens += [dict(variant=name, site=k, ratio_I_gt1=integral_flux(v[k], 1.0) / integral_flux(sp[k], 1.0),
                          ratio_I_gt0p3=integral_flux(v[k], 0.3) / integral_flux(sp[k], 0.3)) for k in sites]
        base.set_primary_options("GSF2026.1", None)
        others = [("int_" + im, FluxModel(interaction_model=im)) for im in ("DPMJETIII193", "EPOSLHC", "QGSJETII04", "SIBYLL23E")]
        others.append(("atm_USStd", FluxModel(density=("CORSIKA", ("USStd", None)))))
        for name, fm in others:
            c = MuonFluxCalculator(fm)
            Xv = {k: c.depth_at_altitude_gcm2(s.alt_m) for k, s in sites.items()}
            v = run_sites(c, X_of=lambda k: Xv[k])
            sens += [dict(variant=name, site=k, ratio_I_gt1=integral_flux(v[k], 1.0) / integral_flux(sp[k], 1.0),
                          ratio_I_gt0p3=integral_flux(v[k], 0.3) / integral_flux(sp[k], 0.3)) for k in sites]
            print(f"{name} done", file=sys.stderr)
            del c
        # NRLMSISE-00 at each site's coordinates (tropical/subtropical profile), January and July
        c = MuonFluxCalculator(FluxModel())
        for month in ("January", "July"):
            for k, s in sites.items():
                c.run.set_density_model(msis_at_site(s.lon_deg, s.lat_deg, month))
                Xk = c.depth_at_altitude_gcm2(s.alt_m)
                (v,) = c.spectra(rc[k], [Xk])
                sens.append(dict(variant=f"atm_MSIS00_site_{month}", site=k,
                                 ratio_I_gt1=integral_flux(v, 1.0) / integral_flux(sp[k], 1.0),
                                 ratio_I_gt0p3=integral_flux(v, 0.3) / integral_flux(sp[k], 0.3), X_gcm2=Xk))
            print(f"MSIS {month} done", file=sys.stderr)
        del c
        for r in sens:
            r.setdefault("X_gcm2", "")
        write_csv(run_dir / "sensitivity.csv", sens)

    # 4. altitude x cutoff map of I(>1 GeV/c) and I(>0.3 GeV/c), baseline model
    mp = []
    if not args.no_map:
        alts = [a for a in MAP_ALTS_M if base.depth_at_altitude_gcm2(a) < base.surface_depth_gcm2]
        if 0.0 not in alts:
            alts = [1.0] + alts  # sea level itself is the model surface; use 1 m
        depths = {a: base.depth_at_altitude_gcm2(a) for a in alts}
        for cut in MAP_CUTS_GV:
            specs = {s.depth_gcm2: s for s in base.spectra(cut or None, sorted(set(depths.values())))}
            for a in alts:
                s = specs[float(depths[a])] if float(depths[a]) in specs else min(
                    specs.values(), key=lambda z: abs(z.depth_gcm2 - depths[a]))
                mp.append(dict(alt_m=a, X_gcm2=depths[a], cutoff_GV=cut, I_gt1=integral_flux(s, 1.0),
                               I_gt0p3=integral_flux(s, 0.3)))
        write_csv(run_dir / "map.csv", mp)

    lines = [f"# Vertical muon flux at the sites (MCEq), run {run_dir.name}",
             f"Cutoffs: {args.cutoffs} epoch {args.epoch}. Baseline: SIBYLL23D, GSF2026.1 (SC24 avg), BK_USStd, theta 0.",
             "I in m^-2 s^-1 sr^-1; only p >= 1 GeV/c is inside the validated range (phase-3 gate).", "",
             "| site | alt_m | X g/cm2 | R_C GV | I(>1) | I(>0.3) | cutoff factor (>1) | mu+/mu- (1-10) | ratio to ref | alt only | cutoff only |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r, d in zip(rows, dec):
        lines.append(f"| {r['site']} | {r['alt_m']:.0f} | {r['X_gcm2']:.1f} | {r['R_C_GV']:.2f} | {r['I_gt1']:.2f} | "
                     f"{r['I_gt0.3']:.2f} | {r['cutoff_factor_gt1']:.3f} | {r['charge_ratio_1_10']:.3f} | "
                     f"{d['ratio_total']:.3f} | {d['ratio_altitude_only']:.3f} | {d['ratio_cutoff_only']:.4f} |")
    if sens:
        lines += ["", "| variant | min ratio_I_gt1 | max ratio_I_gt1 |", "|---|---|---|"]
        for name in dict.fromkeys(s["variant"] for s in sens):
            v = [s["ratio_I_gt1"] for s in sens if s["variant"] == name]
            lines.append(f"| {name} | {min(v):.3f} | {max(v):.3f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(), p_mins_GeVc=list(P_MINS),
                                map_alts_m=[float(a) for a in MAP_ALTS_M], map_cutoffs_GV=list(MAP_CUTS_GV),
                                flux="vertical (theta 0) mu+ + mu-, dN/dp from MCEq dN/dEk (p/E); integral in log p",
                                depth="X(h) of the model atmosphere (vertical), h = alt_m from config/sites.yaml"),
                   outputs=["sites.csv", "decomposition.csv", "sensitivity.csv", "map.csv", "spectra_sites.csv", "summary.md"],
                   inputs=[Path(args.cutoffs), resolve_sites_path()], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
