"""Secular variation of the vertical muon flux from the IGRF-14 cutoff R_C(epoch) at fixed solar modulation.

Inputs: a ``cutoff_points.py --sites ... --epochs ...`` run (vertical R_C per site and epoch). For every site and epoch:
MCEq baseline (SIBYLL23D, GSF 2026.1 with the solar-cycle-24 average modulation, BK_USStd, theta 0) at the site's
altitude, with that epoch's cutoff. Only the cutoff changes between epochs (docs/NOTES.md, "Variación secular").
Writes runs/<run_id>/{secular.csv, summary.md, manifest.json}. I in m^-2 s^-1 sr^-1. No interpretation (rule 6).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

from cutoff.sites import load_site, resolve_sites_path
from flux.mceq_flux import FluxModel, MuonFluxCalculator, integral_flux
from provenance import git_state, make_run_id, write_manifest


def read_cutoffs_by_site_epoch(path) -> dict:
    """{(site, epoch_year): R_C_GV} from a vertical cutoff_points.py run."""
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            out[(r["point"], float(r["epoch_year"]))] = float(r["R_C_GV"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cutoffs", required=True, help="cutoffs.csv of a vertical cutoff_points.py run with several epochs")
    ap.add_argument("--ref-epoch", type=float, default=2025.0)
    ap.add_argument("--topic", default="flux-secular")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    rc = read_cutoffs_by_site_epoch(args.cutoffs)
    sites = list(dict.fromkeys(s for s, _ in rc))
    calc = MuonFluxCalculator(FluxModel())
    rows = []
    for site in sites:
        X = calc.depth_at_altitude_gcm2(load_site(site).alt_m)
        for ep in sorted(e for s, e in rc if s == site):
            (s,) = calc.spectra(rc[(site, ep)], [X])
            rows.append(dict(site=site, epoch_year=ep, R_C_GV=rc[(site, ep)], X_gcm2=X,
                             I_gt1=integral_flux(s, 1.0), I_gt0p3=integral_flux(s, 0.3)))
        print(f"{site} done", file=sys.stderr)
    ref = {r["site"]: r for r in rows if abs(r["epoch_year"] - args.ref_epoch) < 1e-9}
    for r in rows:
        b = ref.get(r["site"])
        r["I_gt1_over_ref"] = r["I_gt1"] / b["I_gt1"] if b else float("nan")
        r["dR_C_vs_ref_GV"] = r["R_C_GV"] - b["R_C_GV"] if b else float("nan")
        r["ref_epoch"] = args.ref_epoch
    with open(run_dir / "secular.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# Secular variation (IGRF-14 cutoff, fixed SC24-average modulation), run {run_dir.name}",
             f"Cutoffs: {args.cutoffs}. Reference epoch {args.ref_epoch}. I in m^-2 s^-1 sr^-1. No interpretation.", "",
             "| site | epoch | R_C GV | ΔR_C vs ref GV | I(>1) | I(>1)/I_ref | I(>0.3) |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['site']} | {r['epoch_year']:g} | {r['R_C_GV']:.2f} | {r['dR_C_vs_ref_GV']:+.2f} | "
                     f"{r['I_gt1']:.3f} | {r['I_gt1_over_ref']:.4f} | {r['I_gt0p3']:.3f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(baseline=FluxModel().as_dict(), note="only the cutoff changes between epochs"),
                   outputs=["secular.csv", "summary.md"], inputs=[Path(args.cutoffs), resolve_sites_path()],
                   wall_time_s=time.perf_counter() - t0, start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
