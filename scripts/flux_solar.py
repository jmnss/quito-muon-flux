"""Monthly solar modulation of the vertical muon flux at fixed geomagnetic cutoff (GSF 2026.1 monthly phi).

For every site and month in [--from, --to]: MCEq baseline (SIBYLL23D, BK_USStd, theta 0) at the site's altitude and the
site's vertical R_C from a cutoff_points.py run (one epoch, fixed), with the GSF primary modulated for that month.
Reference: the same with GSF's solar-cycle-24 average (time_interval None). Only the modulation changes
(docs/NOTES.md, "Modulación solar mensual"). Writes runs/<run_id>/{solar.csv, summary.md, manifest.json}.
I in m^-2 s^-1 sr^-1; phi is GSF's force-field potential in MV. No interpretation (rule 6).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.sites import load_site, resolve_sites_path
from flux.inputs import gsf_phi_table, month_interval, read_site_cutoffs
from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
from provenance import git_state, make_run_id, write_manifest


def months(ym_from: str, ym_to: str):
    """[(year, month), ...] from 'YYYY-MM' to 'YYYY-MM' inclusive."""
    y, m = (int(v) for v in ym_from.split("-"))
    y1, m1 = (int(v) for v in ym_to.split("-"))
    out = []
    while (y, m) <= (y1, m1):
        out.append((y, m))
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sites", nargs="+", default=["usfq_cumbaya"])
    ap.add_argument("--cutoffs", default="runs/20261201-0131_sites-igrf14_0cbbaec/cutoffs.csv")
    ap.add_argument("--epoch", type=float, default=2025.0)
    ap.add_argument("--from", dest="ym_from", default="2008-12")
    ap.add_argument("--to", dest="ym_to", default="2025-12")
    ap.add_argument("--topic", default="flux-solar")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    rc = read_site_cutoffs(args.cutoffs, args.epoch)
    phi = gsf_phi_table()
    calc = MuonFluxCalculator(FluxModel())
    rows = []
    for site in args.sites:
        X = calc.depth_at_altitude_gcm2(load_site(site).alt_m)
        calc.set_primary_options("GSF2026.1", None)
        (s0,) = calc.spectra(rc[site], [X])
        I0, I0b = integral_flux(s0, 1.0), integral_flux(s0, 0.3)
        for y, m in months(args.ym_from, args.ym_to):
            calc.set_primary_options("GSF2026.1", month_interval(y, m))
            (s,) = calc.spectra(rc[site], [X])
            I1, I03 = integral_flux(s, 1.0), integral_flux(s, 0.3)
            rows.append(dict(site=site, year=y, month=m, phi_MV=float(phi[y][m - 1]), R_C_GV=rc[site], X_gcm2=X,
                             I_gt1=I1, I_gt0p3=I03, I_gt1_over_SC24avg=I1 / I0, I_gt0p3_over_SC24avg=I03 / I0b))
        print(f"{site} done", file=sys.stderr)
    with open(run_dir / "solar.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# Monthly solar modulation at fixed cutoff (epoch {args.epoch}), run {run_dir.name}",
             f"Months {args.ym_from}..{args.ym_to}; reference = GSF solar-cycle-24 average. No interpretation.", "",
             "| site | R_C GV | phi range MV | I(>1)/I_SC24 min (month) | max (month) | I(>0.3)/I_SC24 min | max |",
             "|---|---|---|---|---|---|---|"]
    for site in args.sites:
        g = [r for r in rows if r["site"] == site]
        a = np.array([r["I_gt1_over_SC24avg"] for r in g]); b = np.array([r["I_gt0p3_over_SC24avg"] for r in g])
        p = np.array([r["phi_MV"] for r in g])
        lo, hi = g[int(a.argmin())], g[int(a.argmax())]
        lines.append(f"| {site} | {rc[site]:.2f} | {p.min():.0f}–{p.max():.0f} | {a.min():.4f} ({lo['year']}-{lo['month']:02d}) | "
                     f"{a.max():.4f} ({hi['year']}-{hi['month']:02d}) | {b.min():.4f} | {b.max():.4f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(), note="only the GSF monthly modulation changes"),
                   outputs=["solar.csv", "summary.md"], inputs=[Path(args.cutoffs), resolve_sites_path()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
