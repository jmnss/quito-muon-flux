"""Zenith-acceptance effect for the mini-ICAL comparison: data are cos(theta) > 0.98, MCEq was run at theta = 0.

Solid-angle mean over 0.98 <= cos(theta) <= 1 (dOmega = dcos(theta) dphi; azimuthal symmetry assumed, vertical cutoff
17 GV in every direction): <I> = (1/0.02) ∫ I(theta) dcos(theta), trapezoid in cos(theta) on --n-cos equally spaced
nodes, slant depth X(150 m, theta) via MCEq set_theta. Reported per mini-ICAL bin as <I>/I(theta=0) for mu+ + mu-.
Writes runs/<run_id>/{zenith.csv, summary.md, manifest.json}. No interpretation (rule 6).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from flux.convert import bin_average_loglog
from flux.mceq_flux import FluxModel, MuonFluxCalculator
from provenance import git_state, make_run_id, write_manifest

REF = Path("refs_pending/pethuraj2026_miniical_tables.csv")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--alt-m", type=float, default=150.0)
    ap.add_argument("--cutoff-GV", type=float, default=17.0)
    ap.add_argument("--n-cos", type=int, nargs="+", default=[2, 3, 5], help="node counts (convergence levels)")
    ap.add_argument("--topic", default="flux-miniical-zenith")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    lines_ref = [l for l in REF.read_text().splitlines() if l.strip() and not l.startswith("#")]
    bins = [(float(r["p_lo_GeVc"]), float(r["p_hi_GeVc"])) for r in csv.DictReader(lines_ref)]
    model = FluxModel(time_interval=(201812, 201901))
    calc = MuonFluxCalculator(model)
    cache = {}

    def binned(cos_t):
        if cos_t not in cache:
            th = float(np.degrees(np.arccos(min(cos_t, 1.0))))
            calc.set_theta(th)
            (s,) = calc.spectra(args.cutoff_GV, [calc.depth_at_altitude_gcm2(args.alt_m)])
            tot = s.mup + s.mum
            cache[cos_t] = np.array([bin_average_loglog(s.p_GeVc, tot, lo, hi) for lo, hi in bins])
        return cache[cos_t]

    I0 = binned(1.0)
    rows = []
    for n in args.n_cos:
        c = np.linspace(0.98, 1.0, n)
        mean = np.trapezoid(np.array([binned(round(float(x), 12)) for x in c]), c, axis=0) / 0.02
        for (lo, hi), m, i0 in zip(bins, mean, I0):
            rows.append(dict(n_cos=n, p_lo=lo, p_hi=hi, ratio_mean_over_vertical=m / i0))
    calc.set_theta(0.0)
    with open(run_dir / "zenith.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# mini-ICAL acceptance cos>0.98 vs theta=0 (cutoff {args.cutoff_GV} GV everywhere), run {run_dir.name}",
             "No verdict.", "", "| n_cos nodes | <I>/I(0) min | max | mean over bins |", "|---|---|---|---|"]
    for n in args.n_cos:
        r = np.array([x["ratio_mean_over_vertical"] for x in rows if x["n_cos"] == n])
        lines.append(f"| {n} | {r.min():.5f} | {r.max():.5f} | {r.mean():.5f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(model=model.as_dict(), note="vertical cutoff in all directions; azimuthal symmetry"),
                   outputs=["zenith.csv", "summary.md"], inputs=[REF], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
