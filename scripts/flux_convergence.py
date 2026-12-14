"""Phase-3 numerical convergence (docs/rigor.md: >= 3 levels, values and deltas, no verdict).

Parameters varied one at a time around the baseline, at one site (default USFQ, R_C from the 2027.0 run):
  n_sub   : sub-points per bin of the bin-averaged cutoff (64 / 256 / 1024; production 256)
  dXmax   : MCEq maximum depth step, g/cm2 (1.0 / 0.5 / 0.25; MCEq default 1.0)
Quantities: I(>1 GeV/c), I(>0.3 GeV/c) and dN/dp at p = 1 and 10 GeV/c (log-log interpolation).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.sites import load_site, resolve_sites_path
from flux.inputs import read_site_cutoffs
from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
from provenance import git_state, make_run_id, write_manifest


def quantities(s):
    lp, lf = np.log(s.p_GeVc), np.log(np.where(s.total > 0, s.total, 1e-300))
    return dict(I_gt1=integral_flux(s, 1.0), I_gt0p3=integral_flux(s, 0.3),
                dNdp_1=float(np.exp(np.interp(np.log(1.0), lp, lf))),
                dNdp_10=float(np.exp(np.interp(np.log(10.0), lp, lf))))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--cutoffs", default="runs/20261201-0131_sites-igrf14_0cbbaec/cutoffs.csv")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--topic", default="flux-convergence")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    import MCEq.config as config

    site = load_site(args.site)
    R = read_site_cutoffs(args.cutoffs, args.epoch)[args.site]
    calc = MuonFluxCalculator(FluxModel())
    X = calc.depth_at_altitude_gcm2(site.alt_m)
    rows = []
    for n_sub in (64, 256, 1024):
        calc.cutoff_n_sub = n_sub
        (s,) = calc.spectra(R, [X])
        rows.append(dict(parameter="n_sub", level=n_sub, nsteps=int(calc.run.integration_path[0]), **quantities(s)))
    calc.cutoff_n_sub = 256
    dx0 = config.dXmax
    for dx in (1.0, 0.5, 0.25):
        config.dXmax = dx
        calc.run.integration_path = None     # force a new integration path
        (s,) = calc.spectra(R, [X])
        rows.append(dict(parameter="dXmax_gcm2", level=dx, nsteps=int(calc.run.integration_path[0]), **quantities(s)))
    config.dXmax = dx0
    with open(run_dir / "convergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# Phase-3 convergence at {args.site} (alt {site.alt_m} m, X {X:.1f} g/cm2, R_C {R} GV), run {run_dir.name}",
             "No verdict (rule 6). Delta = relative change from the previous level.", "",
             "| parameter | level | MCEq steps | I(>1) | I(>0.3) | dN/dp(1) | dN/dp(10) | Δ I(>1) | Δ I(>0.3) | Δ dN/dp(1) | Δ dN/dp(10) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(rows):
        prev = rows[i - 1] if i and rows[i - 1]["parameter"] == r["parameter"] else None
        d = [f"{r[k] / prev[k] - 1:+.2e}" if prev else "" for k in ("I_gt1", "I_gt0p3", "dNdp_1", "dNdp_10")]
        lines.append(f"| {r['parameter']} | {r['level']} | {r['nsteps']} | {r['I_gt1']:.4f} | {r['I_gt0p3']:.4f} | {r['dNdp_1']:.5g} | "
                     f"{r['dNdp_10']:.5g} | " + " | ".join(d) + " |")
    (run_dir / "convergence.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(), X_gcm2=X, R_C_GV=R,
                                levels=dict(n_sub=[64, 256, 1024], dXmax_gcm2=[1.0, 0.5, 0.25])),
                   outputs=["convergence.csv", "convergence.md"], inputs=[Path(args.cutoffs), resolve_sites_path()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
