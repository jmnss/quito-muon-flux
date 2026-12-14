"""Parametric feasibility of a two-paddle coincidence telescope (e.g. QuarkNet counters) for N–S and E–W asymmetries.

Reuses scripts/feasibility_ew.telescope_rate (two coaxial a×a squares at separation d, Monte Carlo acceptance) with the
intensity maps of flux_directions.py runs: IGRF cutoffs and, optionally, traced-dipole cutoffs, so the part of the
asymmetry due to the field (IGRF − dipole) is shown. Paddle sizes are PARAMETRIC (real QuarkNet dimensions:
NEEDS_USER_INPUT). Efficiency eps = 1, no building, no muon bending in the atmosphere, Poisson only.
A_NS = (S − N)/(S + N), A_EW = (W − E)/(W + E). Writes runs/<id>/{telescope_ns.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feasibility_ew import (SECONDS_PER_HOUR, IntensityMap, read_directions, telescope_rate,  # noqa: E402
                            total_counts_for_sigma)

__all__ = ["IntensityMap", "pair_asymmetries"]


def pair_asymmetries(imap, Zt_deg, a_cm, d_cm, n=400_000, seed=0, eps=1.0):
    """Rates (Hz) towards N, E, S, W at zenith Zt and the asymmetries A_NS, A_EW (same seed for all four)."""
    r = {az: telescope_rate(imap, Zt_deg, az, a_cm, d_cm, n=n, seed=seed, eps=eps)["rate_hz"]
         for az in (0.0, 90.0, 180.0, 270.0)}
    N, E, S, W = r[0.0], r[90.0], r[180.0], r[270.0]
    return {"N_hz": N, "E_hz": E, "S_hz": S, "W_hz": W, "A_NS": (S - N) / (S + N), "A_EW": (W - E) / (W + E)}


def hours_per_orientation(A, rate_mean_hz, sigma):
    return total_counts_for_sigma(A, sigma) / 2.0 / rate_mean_hz / SECONDS_PER_HOUR


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--flux-igrf", default="runs/20261202-1045_flux-directions_ed16d22/directions.csv")
    ap.add_argument("--flux-dipole", default=None)
    ap.add_argument("--column", default="I_gt0p3")
    ap.add_argument("--a-cm", type=float, nargs="+", default=[10.0, 20.0, 30.0])
    ap.add_argument("--d-over-a", type=float, nargs="+", default=[1.0, 2.0])
    ap.add_argument("--zenith", type=float, nargs="+", default=[30.0, 45.0])
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--topic", default="feasibility-ns-telescope")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    from provenance import git_state, make_run_id, write_manifest
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    maps = {"igrf": read_directions(args.flux_igrf, args.column)}
    if args.flux_dipole:
        maps["dipole"] = read_directions(args.flux_dipole, args.column)
    rows = []
    for a in args.a_cm:
        for q in args.d_over_a:
            for z in args.zenith:
                res = {k: pair_asymmetries(m, z, a, q * a, n=args.n, seed=args.seed) for k, m in maps.items()}
                ig = res["igrf"]
                mean_ns = (ig["N_hz"] + ig["S_hz"]) / 2
                row = {"a_cm": a, "d_cm": q * a, "zenith_deg": z, "rate_N_hz": ig["N_hz"], "rate_S_hz": ig["S_hz"],
                       "A_NS_igrf": ig["A_NS"], "A_EW_igrf": ig["A_EW"],
                       "h_per_orient_5sigma_NS": hours_per_orientation(ig["A_NS"], mean_ns, abs(ig["A_NS"]) / 5),
                       "h_per_orient_sigma0p005_NS": hours_per_orientation(ig["A_NS"], mean_ns, 0.005)}
                if "dipole" in res:
                    row.update({"A_NS_dipole": res["dipole"]["A_NS"], "A_NS_field": ig["A_NS"] - res["dipole"]["A_NS"],
                                "h_per_orient_5sigma_field_NS": hours_per_orientation(
                                    ig["A_NS"], mean_ns, abs(ig["A_NS"] - res["dipole"]["A_NS"]) / 5)})
                rows.append(row)
    with open(run_dir / "telescope_ns.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    L = [f"# Two-paddle coincidence telescope, N–S and E–W (parametric sizes; {args.column})", "",
         f"Run `{run_dir.name}`. A_NS = (S − N)/(S + N). Model rates, eps = 1, Poisson only. Paddle sizes are"
         " parametric (QuarkNet dimensions NEEDS_USER_INPUT).", "",
         "| a (cm) | d (cm) | Z | rate N (Hz) | A_NS IGRF | A_EW IGRF | h/orient. 5σ NS | h/orient. σ=0.005 |"
         + (" A_NS dipole | A_NS field | h/orient. 5σ field |" if args.flux_dipole else ""),
         "|---|---|---|---|---|---|---|---|" + ("---|---|---|" if args.flux_dipole else "")]
    for r in rows:
        s = (f"| {r['a_cm']:g} | {r['d_cm']:g} | {r['zenith_deg']:g} | {r['rate_N_hz']:.3f} | {100*r['A_NS_igrf']:+.2f} %"
             f" | {100*r['A_EW_igrf']:+.2f} % | {r['h_per_orient_5sigma_NS']:.1f} | {r['h_per_orient_sigma0p005_NS']:.1f} |")
        if args.flux_dipole:
            s += (f" {100*r['A_NS_dipole']:+.2f} % | {100*r['A_NS_field']:+.2f} % |"
                  f" {r['h_per_orient_5sigma_field_NS']:.1f} |")
        L.append(s)
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"detector": "two coaxial a x a paddles at separation d, coincidence, eps 1",
                            "intensity": args.column, "not_modelled": "building, bending, threshold, background"},
                   outputs=["telescope_ns.csv", "summary.md"],
                   inputs=[Path(args.flux_igrf)] + ([Path(args.flux_dipole)] if args.flux_dipole else []),
                   wall_time_s=time.perf_counter() - t0, seed=args.seed,
                   notes="Feasibility only; parametric paddle sizes.", start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
