"""Vertical cutoffs in an axial centred dipole with a solid Earth: our tracer vs OTSO (audit 2026-12-07, ME-5).

Question (NEXT.md, JMN 2026-12-04: "no sabemos si es un error local"): tests/test_dipole_validation.py finds, with a solid
Earth, cutoffs above Störmer by +3.3/+13.2/+15.5/+7.1 % at 10-40 deg (strict xfail). Does an independent code see them?

Same geometry in both codes: B0 of IGRF-14 at the epoch, moment along −z; start at 20 km geodetic (WGS84) along the ellipsoid
normal, longitude 0; crash below 20 km geodetic; escape at 25 a; dR 0.01 GV. (The slow test uses a sphere; OTSO's start and
crash surfaces are geodetic, so the comparison is made on the ellipsoid.) OTSO as in scripts/otso_crosscheck.py: 4RK, 1 % of
the gyration period, 200 000 steps, scan to 0 GV. Criterion fixed before running (docs/NOTES.md 2026-12-07):
|R_C(ours) − R_C(OTSO)| <= 0.05 GV at every latitude.

Runs in ``.venv-otso``::  PYTHONPATH=src .venv-otso/bin/python scripts/otso_dipole_vertical.py
Writes runs/<id>/{comparison.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

TOL_GV = 0.05   # fixed before running (docs/NOTES.md 2026-12-07)


def axial_gauss_lists(B0_nT):
    """(g, h, N) in OTSO's order g(0,0), g(1,0), g(1,1) for a dipole with moment along −z and equatorial field B0."""
    return [0.0, -float(B0_nT), 0.0], [0.0, 0.0, 0.0], 1


def agreement(ours, otso):
    """(all |Δ| <= TOL_GV, {lat: R_C(ours) − R_C(OTSO)})."""
    if set(ours) != set(otso):
        raise ValueError("latitude sets differ")
    d = {k: ours[k] - otso[k] for k in ours}
    return all(abs(v) <= TOL_GV + 1e-9 for v in d.values()), d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--lats", type=float, nargs="+", default=[0.0, 10.0, 20.0, 30.0, 40.0])
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--dR", type=float, default=0.01)
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--topic", default="otso-dipole-vertical")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t_all = time.perf_counter()
    import numpy as np
    import OTSO

    from cutoff.coords import geodetic_to_cartesian_a, geodetic_up_unit
    from cutoff.field import DipoleField, IGRFField
    from cutoff.scan import FORBIDDEN_RUN_GV, cutoffs, scan_rigidity
    from cutoff.stormer import dipole_M_GV, geomagnetic_latitude_deg, stormer_vertical_GV
    from provenance import git_state, make_run_id, write_manifest
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    igrf = IGRFField(args.epoch)
    g1 = igrf.g10_g11_h11_nT
    B0_nT, M = math.sqrt(sum(v * v for v in g1)), dipole_M_GV(*g1)
    axis = np.array([0.0, 0.0, -1.0])
    field = DipoleField(axis, B0_nT * 1e-9)

    R_S, ours = {}, {}
    for lat in args.lats:
        x0 = geodetic_to_cartesian_a(lat, 0.0, 20.0)
        R_S[lat] = float(stormer_vertical_GV(geomagnetic_latitude_deg(x0, axis), float(np.linalg.norm(x0)), M))
        scan = scan_rigidity(field, x0, geodetic_up_unit(lat, 0.0), 1.5 * R_S[lat], dR_GV=args.dR,
                             forbidden_run_GV=FORBIDDEN_RUN_GV, n_workers=args.cores, earth="ellipsoid")
        ours[lat] = cutoffs(scan)
        print(f"ours lat {lat:g}: R_S {R_S[lat]:.4f} {ours[lat]}", file=sys.stderr, flush=True)

    g, h, N = axial_gauss_lists(B0_nT)
    name = {lat: f"lat{lat:g}" for lat in args.lats}
    res = OTSO.cutoff(
        Stations=[], customlocations=[[name[lat], lat, 0.0] for lat in args.lats], cutoff_comp="Vertical",
        datetime_params={"year": int(args.epoch), "month": 1, "day": 1, "hour": 0, "minute": 0, "second": 0},
        magfield_params={"internalmag": "Custom Gauss", "externalmag": "NONE", "magnetopause": "Sphere", "spheresize": 25.0},
        custom_field_params={"g": g, "h": h, "max_degree": N},
        integration_params={"intmodel": "4RK", "gyropercent": 1.0, "startaltitude": 20.0, "minaltitude": 20.0,
                            "maxdistance": 0, "maxsteps": 200000},
        particle_params={"Anum": 1, "anti": "YES"},
        rigidity_params={"startrigidity": 22.0, "endrigidity": 0.0, "rigiditystep": args.dR, "rigidityscan": "OFF"},
        coordinate_params={"inputcoord": "GDZ"}, computation_params={"corenum": args.cores, "Verbose": False})
    df = res[0]
    otso = {lat: {k: float(df[name[lat]][c]) for k, c in (("R_U_GV", "Ru"), ("R_L_GV", "Rl"), ("R_C_GV", "Rc"))}
            for lat in args.lats}
    ok, delta = agreement({k: v["R_C_GV"] for k, v in ours.items()}, {k: v["R_C_GV"] for k, v in otso.items()})

    rows = [{"lat_deg": lat, "R_S_GV": R_S[lat], **{f"ours_{k}": v for k, v in ours[lat].items()},
             **{f"otso_{k}": v for k, v in otso[lat].items()}, "delta_R_C_GV": delta[lat],
             "ours_excess_rel": ours[lat]["R_C_GV"] / R_S[lat] - 1, "otso_excess_rel": otso[lat]["R_C_GV"] / R_S[lat] - 1}
            for lat in args.lats]
    with open(run_dir / "comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    L = [f"# Axial dipole + solid Earth (WGS84), vertical cutoffs, epoch {args.epoch}: our tracer vs OTSO", "",
         f"Criterion (fixed before running): |ΔR_C| <= {TOL_GV} GV at every latitude: {'PASS' if ok else 'FAIL'}", "",
         "| lat | R_S | R_C ours | R_C OTSO | Δ | excess over R_S, ours | excess, OTSO |", "|---|---|---|---|---|---|---|"]
    L += [f"| {r['lat_deg']:g} | {r['R_S_GV']:.3f} | {r['ours_R_C_GV']:.2f} | {r['otso_R_C_GV']:.2f} | {r['delta_R_C_GV']:+.2f} | "
          f"{100 * r['ours_excess_rel']:+.2f} % | {100 * r['otso_excess_rel']:+.2f} % |" for r in rows]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    import importlib.metadata
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"field_model": "axial centred dipole, B0 of IGRF-14", "B0_nT": B0_nT, "field_epoch": args.epoch,
                            "definitions": "see module docstring", "criterion_GV": TOL_GV, "passed": ok,
                            "OTSO": importlib.metadata.version("OTSO")},
                   outputs=["comparison.csv", "summary.md"], inputs=[Path(igrf.shc_path)],
                   wall_time_s=time.perf_counter() - t_all, start_state=start_state)
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
