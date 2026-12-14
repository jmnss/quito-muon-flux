"""T18, audit 2026-12-09 (R1-G1): weight with which the transport part of the zenith dependence (muon decay, energy
loss) feels the bending along the curved path, relative to the straight path at Z - delta assumed by
muon_bending_estimate.py.

Along the real path the zenith goes from Z - delta at production to Z at the ground: Z(s) = Z - K q g F(s) with
F(s) = ∫_0^s ds'/p (s from the ground up). To first order, a transport exponent ∫ w(s) f(Z(s)) ds changes by
c × [its change on a straight path at Z - delta], with c = ∫ F w ds / (F_max ∫ w ds). Decay: w = 1/p (c = 1/2 for any
p(s)); energy loss: w = rho (density), i.e. the weight of the
slant depth; the variation of dE/dX with E along the path is not included. p(s) grows upwards with MCEq's stopping power, as in flux.bending.
Writes runs/<id>/{weights.csv, summary.md, manifest.json}. It does not split the slope of I between production and
transport (not computed).
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp


def path_weights(s_m, p_GeVc, w_loss):
    """(c_decay, c_loss) on a path sampled at s_m (from the ground up) with momentum p(s) and loss weight w_loss(s)."""
    s, p, rho = (np.asarray(v, float) for v in (s_m, p_GeVc, w_loss))
    F = cumulative_trapezoid(1.0 / p, s, initial=0.0)
    c_decay = np.trapezoid(F / p, s) / (F[-1] * np.trapezoid(1.0 / p, s))
    c_loss = np.trapezoid(F * rho, s) / (F[-1] * np.trapezoid(rho, s))
    return float(c_decay), float(c_loss)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--zenith", type=float, nargs="+", default=[30.0, 45.0, 60.0])
    ap.add_argument("--h-prod-km", type=float, nargs="+", default=[10.0, 15.0, 20.0])
    ap.add_argument("--p-ground", type=float, nargs="+", default=[1.0, 2.0, 5.0], help="GeV/c at the ground")
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--topic", default="bending-path-weights-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from cutoff.sites import load_site
    from flux.mceq_flux import FluxModel, MuonFluxCalculator
    from provenance import git_state, make_run_id, write_manifest
    spec = importlib.util.spec_from_file_location("mbe", Path(__file__).with_name("muon_bending_estimate.py"))
    mbe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mbe)

    site = load_site(args.site)
    model = FluxModel()
    calc = MuonFluxCalculator(model)
    calc.set_theta(0.0)
    Xv, dEdX, m_mu = mbe.depth_and_loss(calc, 1000.0 * max(args.h_prod_km) + 1000.0)
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    rows = []
    for Z in args.zenith:
        c = math.cos(math.radians(Z))
        for hp in args.h_prod_km:
            h = np.linspace(site.alt_m, 1000.0 * hp, 4000)
            X = (Xv(site.alt_m) - np.array([Xv(v) for v in h])) / c          # slant depth below each point, g/cm²
            s = (h - site.alt_m) / c
            for pg in args.p_ground:
                E = solve_ivp(lambda x, E: [dEdX(E[0])], (0.0, X[-1]), [math.hypot(pg, m_mu)], t_eval=X, rtol=1e-9).y[0]
                p = np.sqrt(np.maximum(E ** 2 - m_mu ** 2, 1e-30))
                cd, cl = path_weights(s, p, np.gradient(X, s))
                rows.append({"zenith_deg": Z, "h_prod_km": hp, "p_ground_GeVc": pg, "p_prod_GeVc": float(p[-1]),
                             "c_decay": cd, "c_loss": cl})
    with open(run_dir / "weights.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    cl = [r["c_loss"] for r in rows]
    L = [f"# Weight of the transport part along the curved muon path ({args.topic})", "",
         f"Run `{run_dir.name}`. c = 1 would make the I(Z − δ) mapping of muon_bending_estimate.py exact for that part. "
         f"c_decay: {min(r['c_decay'] for r in rows):.3f}–{max(r['c_decay'] for r in rows):.3f}; c_loss: "
         f"{min(cl):.3f}–{max(cl):.3f}. Production part not computed. No verdict.", "",
         "| Z | h_prod (km) | p ground (GeV/c) | p prod (GeV/c) | c_decay | c_loss |", "|---|---|---|---|---|---|"]
    L += [f"| {r['zenith_deg']:g} | {r['h_prod_km']:g} | {r['p_ground_GeVc']:g} | {r['p_prod_GeVc']:.2f} | "
          f"{r['c_decay']:.3f} | {r['c_loss']:.3f} |" for r in rows]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics={"model": model.as_dict(), "site": args.site, "definitions": "this script's docstring",
                            "atmosphere": "MCEq density model (flat, Z <= 60 deg)"},
                   outputs=["weights.csv", "summary.md"], inputs=[], wall_time_s=time.perf_counter() - t0,
                   start_state=start_state, notes="Audit 2026-12-09 R1-G1; LOG.md 2026-12-09.")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
