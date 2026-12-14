"""Flux through a horizontal surface, zenith 0-60 deg, from a flux_directions.py run (no new MCEq runs).

J = ∫dφ ∫ I(θ, φ) cos θ sin θ dθ over θ ≤ 60° (flux.angular.horizontal_flux), for I(>1) and I(>0.3 GeV/c) with
(a) the cutoff of each direction, (b) the vertical cutoff for every direction (approximation D3), (c) for I(>1), no
geomagnetic cutoff. Angular resolution in 3 levels each (rule 6, no verdict): zenith steps 60/30/15 deg (8 azimuths) and
2/4/8 azimuths (15 deg zenith step). Writes runs/<run_id>/{angular.csv, summary.md, manifest.json}. J in m^-2 s^-1.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from flux.angular import horizontal_flux
from provenance import git_state, make_run_id, write_manifest

COLS = {"I_gt1": "I(>1) own cutoff", "I_gt1_vertical_cutoff": "I(>1) vertical cutoff",
        "I_gt1_no_geomag_cutoff": "I(>1) no geomag cutoff", "I_gt0p3": "I(>0.3) own cutoff",
        "I_gt0p3_vertical_cutoff": "I(>0.3) vertical cutoff"}


def grid(rows, col, zeniths, azimuths):
    """(n_zenith, n_azimuth) array of ``col``; the vertical row is repeated over azimuths."""
    out = np.empty((len(zeniths), len(azimuths)))
    for i, z in enumerate(zeniths):
        for j, a in enumerate(azimuths):
            r = [x for x in rows if float(x["zenith_deg"]) == z and (z == 0 or float(x["azimuth_deg"]) == a)]
            if not r:
                raise KeyError(f"missing direction Z={z} Az={a}")
            out[i, j] = float(r[0][col])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--directions-run", required=True)
    ap.add_argument("--topic", default="flux-angular")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    src = Path(args.directions_run) / "directions.csv"
    rows = list(csv.DictReader(open(src)))
    levels = [("zenith_step_deg", 60, [0, 60], [0, 45, 90, 135, 180, 225, 270, 315]),
              ("zenith_step_deg", 30, [0, 30, 60], [0, 45, 90, 135, 180, 225, 270, 315]),
              ("zenith_step_deg", 15, [0, 15, 30, 45, 60], [0, 45, 90, 135, 180, 225, 270, 315]),
              ("n_azimuth", 2, [0, 15, 30, 45, 60], [0, 180]),
              ("n_azimuth", 4, [0, 15, 30, 45, 60], [0, 90, 180, 270]),
              ("n_azimuth", 8, [0, 15, 30, 45, 60], [0, 45, 90, 135, 180, 225, 270, 315])]
    out = []
    for par, lev, zs, azs in levels:
        J = {c: horizontal_flux(zs, grid(rows, c, zs, azs)) for c in COLS}
        out.append(dict(parameter=par, level=lev, **{f"J_{c}": v for c, v in J.items()},
                        ratio_own_over_vertical_gt1=J["I_gt1"] / J["I_gt1_vertical_cutoff"],
                        ratio_own_over_vertical_gt0p3=J["I_gt0p3"] / J["I_gt0p3_vertical_cutoff"],
                        ratio_own_over_nogeomag_gt1=J["I_gt1"] / J["I_gt1_no_geomag_cutoff"]))
    with open(run_dir / "angular.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader(); w.writerows(out)
    lines = [f"# Horizontal-surface flux, zenith 0-60 deg, run {run_dir.name}", f"Source: {src}. J in m^-2 s^-1. No verdict.",
             "", "| parameter | level | J(>1) own | J(>1) vertical R_C | own/vertical (>1) | own/vertical (>0.3) | own/no geomag (>1) | Δ own/vertical (>1) |",
             "|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(out):
        prev = out[i - 1] if i and out[i - 1]["parameter"] == r["parameter"] else None
        d = f"{r['ratio_own_over_vertical_gt1'] / prev['ratio_own_over_vertical_gt1'] - 1:+.2e}" if prev else ""
        lines.append(f"| {r['parameter']} | {r['level']} | {r['J_I_gt1']:.3f} | {r['J_I_gt1_vertical_cutoff']:.3f} | "
                     f"{r['ratio_own_over_vertical_gt1']:.4f} | {r['ratio_own_over_vertical_gt0p3']:.4f} | "
                     f"{r['ratio_own_over_nogeomag_gt1']:.4f} | {d} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(integral="J = int dphi int I cos(th) sin(th) dth, th <= 60 deg; trapezoid",
                                note="post-processing of flux_directions.py; no MCEq run"),
                   outputs=["angular.csv", "summary.md"], inputs=[src], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
