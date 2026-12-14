"""Muon flux by arrival direction at one site: MCEq at zenith Z with the cutoff R_C(Z, Az) of that direction.

Inputs: a ``cutoff_points.py --directions`` run (R_C per zenith/azimuth; the vertical row too). For every direction:
slant depth X(h, Z) of the model atmosphere at the site altitude; I(>1 GeV/c) and I(>0.3 GeV/c) with
(a) the direction's own cutoff, (b) the vertical cutoff used for every direction (decision D3's approximation),
(c) no geomagnetic cutoff (MCEq floor only). Baseline model otherwise (docs/NOTES.md, "Fase 3").
Writes runs/<run_id>/{directions.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

from cutoff.sites import load_site, resolve_sites_path
from flux.inputs import read_direction_cutoffs
from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
from provenance import git_state, make_run_id, write_manifest


def model_from_args(args) -> FluxModel:
    """FluxModel with the interaction and primary models of the command line (defaults = baseline)."""
    return FluxModel(interaction_model=args.interaction, primary=args.primary)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cutoffs", required=True, help="cutoffs.csv of a cutoff_points.py --directions run")
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--topic", default="flux-directions")
    ap.add_argument("--runs-dir", default="runs")
    ap.add_argument("--interaction", default=FluxModel.interaction_model,
                    help="MCEq interaction model (baseline SIBYLL23D; sensitivities in NOTES.md D5)")
    ap.add_argument("--primary", default=FluxModel.primary, help="GSF<version> or H3a (NOTES.md D4)")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    site = load_site(args.site)
    rc = read_direction_cutoffs(args.cutoffs, args.site, args.epoch)
    R_vert = rc[(0.0, 0.0)]
    model = model_from_args(args)
    calc = MuonFluxCalculator(model)
    rows = []
    for Z in sorted({z for z, _ in rc}):
        calc.set_theta(Z)
        X = calc.depth_at_altitude_gcm2(site.alt_m)
        (s_vert,) = calc.spectra(R_vert, [X])
        (s_none,) = calc.spectra(None, [X])
        for (z, Az), R in sorted(rc.items()):
            if z != Z:
                continue
            (s,) = calc.spectra(R, [X])
            rows.append(dict(zenith_deg=Z, azimuth_deg=Az, R_C_GV=R, X_slant_gcm2=X,
                             I_gt1=integral_flux(s, 1.0), I_gt0p3=integral_flux(s, 0.3),
                             I_gt1_vertical_cutoff=integral_flux(s_vert, 1.0),
                             I_gt0p3_vertical_cutoff=integral_flux(s_vert, 0.3),
                             I_gt1_no_geomag_cutoff=integral_flux(s_none, 1.0),
                             charge_ratio_1_10=integral_flux(s, 1.0, 10.0, "mup") / integral_flux(s, 1.0, 10.0, "mum")))
        print(f"Z={Z} done", file=sys.stderr)
    with open(run_dir / "directions.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# Muon flux by direction at {args.site} (alt {site.alt_m} m), run {run_dir.name}",
             f"Cutoffs: {args.cutoffs} (epoch {args.epoch}); vertical R_C = {R_vert} GV. I in m^-2 s^-1 sr^-1.", "",
             "| Z | Az (from) | R_C GV | X slant | I(>1) | I(>1) w/ vertical R_C | own/vertical | I(>0.3) | own/vertical (>0.3) |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['zenith_deg']:g} | {r['azimuth_deg']:g} | {r['R_C_GV']:.2f} | {r['X_slant_gcm2']:.1f} | "
                     f"{r['I_gt1']:.3f} | {r['I_gt1_vertical_cutoff']:.3f} | {r['I_gt1'] / r['I_gt1_vertical_cutoff']:.4f} | "
                     f"{r['I_gt0p3']:.3f} | {r['I_gt0p3'] / r['I_gt0p3_vertical_cutoff']:.4f} |")
    lines += ["", "East-west asymmetry (I_W - I_E)/(I_W + I_E), geographic Az 270 (from W) vs 90 (from E):", ""]
    for Z in sorted({r["zenith_deg"] for r in rows if r["zenith_deg"] > 0}):
        e = [r for r in rows if r["zenith_deg"] == Z and r["azimuth_deg"] == 90.0]
        w_ = [r for r in rows if r["zenith_deg"] == Z and r["azimuth_deg"] == 270.0]
        if e and w_:
            for k in ("I_gt1", "I_gt0p3"):
                a = (w_[0][k] - e[0][k]) / (w_[0][k] + e[0][k])
                lines.append(f"- Z = {Z:g}°, {k}: {a:+.4f}")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(), model=model.as_dict(), note="theta set per zenith; slant depth X(h, Z)",
                                directions=[list(k) for k in rc]),
                   outputs=["directions.csv", "summary.md"], inputs=[Path(args.cutoffs), resolve_sites_path()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
