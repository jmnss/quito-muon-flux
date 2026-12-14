"""Comparison (NOT a gate) of MCEq vertical muon spectra with mini-ICAL (Madurai, 150 m, vertical cutoff 17 GV).

Reference: refs_pending/pethuraj2026_miniical_tables.csv (Pethuraj et al., arXiv:2607.23330v2, App. Tables 1-2, cos > 0.98).
Model: baseline (SIBYLL23D, GSF 2026.1 with the modulation of the data month, Dec 2018; BK_USStd; theta 0); depth X(150 m)
of the model atmosphere (the paper gives no pressure). Cutoff variants: 17 GV (the paper's vertical value), 12.35 GV
(USFQ) and none (MCEq floor). Writes runs/<run_id>/{compare.csv, summary.md, manifest.json}.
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


def load(path):
    lines = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    rows = list(csv.DictReader(lines))
    out = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    out["p_lo"], out["p_hi"] = out.pop("p_lo_GeVc"), out.pop("p_hi_GeVc")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--alt-m", type=float, default=150.0)
    ap.add_argument("--topic", default="flux-compare-miniical")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    t = load(REF)
    calc = MuonFluxCalculator(FluxModel(time_interval=(201812, 201901)))
    X = calc.depth_at_altitude_gcm2(args.alt_m)
    rows = []
    for name, cut in (("cutoff_17GV", 17.0), ("cutoff_12.35GV", 12.35), ("no_geomag_cutoff", None)):
        (s,) = calc.spectra(cut, [X])
        for i in range(len(t["p_lo"])):
            lo, hi = t["p_lo"][i], t["p_hi"][i]
            mp, mm = bin_average_loglog(s.p_GeVc, s.mup, lo, hi), bin_average_loglog(s.p_GeVc, s.mum, lo, hi)
            dp, dm = t["flux_mup"][i], t["flux_mum"][i]
            ep, em = t["err_mup"][i], t["err_mum"][i]
            rows.append(dict(variant=name, p_lo=lo, p_hi=hi, mceq_mup=mp, mceq_mum=mm, data_mup=dp, data_mum=dm,
                             ratio_mup=mp / dp, ratio_mum=mm / dm, ratio_tot=(mp + mm) / (dp + dm),
                             pull_mup=(mp - dp) / ep, pull_mum=(mm - dm) / em,
                             charge_ratio_mceq=mp / mm, charge_ratio_data=dp / dm))
    with open(run_dir / "compare.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = [f"# MCEq vs mini-ICAL (comparison, not a gate), run {run_dir.name}",
             f"X(150 m) = {X:.1f} g/cm2 (BK_USStd). 27 bins, 1.02-28.6 GeV/c. Errors: paper's stat+sys combined.", "",
             "| variant | ratio_tot range | mean ratio_tot | chi2(mu+)/27 | chi2(mu-)/27 | mean charge ratio MCEq / data |",
             "|---|---|---|---|---|---|"]
    for name in dict.fromkeys(r["variant"] for r in rows):
        g = [r for r in rows if r["variant"] == name]
        rt = np.array([r["ratio_tot"] for r in g])
        c2p = np.sum([r["pull_mup"] ** 2 for r in g]) / len(g)
        c2m = np.sum([r["pull_mum"] ** 2 for r in g]) / len(g)
        cr = np.mean([r["charge_ratio_mceq"] for r in g]) / np.mean([r["charge_ratio_data"] for r in g])
        lines.append(f"| {name} | {rt.min():.3f}–{rt.max():.3f} | {rt.mean():.3f} | {c2p:.2f} | {c2m:.2f} | {cr:.3f} |")
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics=dict(model=FluxModel(time_interval=(201812, 201901)).as_dict(), X_gcm2=X,
                                note="comparison only; errors are the paper's combined uncertainties"),
                   outputs=["compare.csv", "summary.md"], inputs=[REF], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state)
    return 0


if __name__ == "__main__":
    sys.exit(main())
