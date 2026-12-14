"""Convergence study of R_U, R_L, R_C (docs/rigor.md protocol): one parameter varied over 3 levels at a time,
the others held at their production values (ΔR = 0.01 GV, rtol = 1e-8, s_max = 1000 a by default).

Points: ``--dipole-lats`` (axial centred dipole with B0 of IGRF-14 at --epoch, spherical Earth or none with
--no-solid-earth, start 20 km, radial
vertical) and/or ``--sites`` (IGRF at --epoch, WGS84 ellipsoid, as scripts/cutoff_points.py). No verdict is
written: the table reports values, deltas between consecutive levels and the observed order
p = log(|f1 − f2| / |f2 − f3|) / log(level ratio).

Usage: python scripts/convergence.py --dipole-lats 0 30 --n-workers 8
       python scripts/convergence.py --sites usfq_cumbaya --epoch 2027.0 --n-workers 8
"""
from __future__ import annotations

import argparse
import csv
import inspect
import math
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.constants import A_REF_KM
from cutoff.coords import geodetic_to_cartesian_a, geodetic_up_unit
from cutoff.field import DipoleField, IGRFField
from cutoff.scan import FORBIDDEN_RUN_GV, cutoffs, scan_rigidity
from cutoff.sites import load_site, resolve_sites_path
from cutoff.stormer import dipole_M_GV, stormer_vertical_GV
from cutoff.tracer import trace
from provenance import git_state, make_run_id, write_manifest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cutoff_points import stormer_at  # noqa: E402

START_FACTOR = 1.5   # scan starts at START_FACTOR x R_S (unchanged since phase 2a)

COLUMNS = ["point", "parameter", "level", "dR_GV", "rtol", "s_max_a", "max_step_a", "R_S_GV", "R_U_GV", "R_L_GV", "R_C_GV",
           "n_traced", "n_trapped", "wall_time_s", "start_margin_GV"]


def main(argv=None) -> Path:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dipole-lats", type=float, nargs="*", default=[])
    ap.add_argument("--sites", nargs="*", default=[])
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--dR-levels", type=float, nargs=3, default=[0.04, 0.02, 0.01])
    ap.add_argument("--rtol-levels", type=float, nargs=3, default=[1e-6, 1e-8, 1e-10])
    ap.add_argument("--smax-levels", type=float, nargs=3, default=[300.0, 1000.0, 3000.0])
    ap.add_argument("--base-dR", type=float, default=None, help="default: finest dR level")
    ap.add_argument("--base-rtol", type=float, default=None, help="default: middle rtol level")
    ap.add_argument("--base-smax", type=float, default=None, help="default: middle s_max level")
    ap.add_argument("--maxstep-levels", type=float, nargs=3, default=None,
                    help="optional 4th parameter: max integration step (units of a), e.g. 0.05 0.02 0.01")
    ap.add_argument("--base-maxstep", type=float, default=0.05, help="production max_step (units of a)")
    ap.add_argument("--forbidden-run", type=float, default=FORBIDDEN_RUN_GV)
    ap.add_argument("--n-workers", type=int, default=8)
    ap.add_argument("--runs-dir", default="runs")
    ap.add_argument("--no-solid-earth", action="store_true",
                    help='dipole points only: earth="none" (approved phase-2a criterion, NOTES.md 2026-12-01)')
    args = ap.parse_args(argv)
    if args.no_solid_earth and args.sites:
        ap.error("--no-solid-earth applies only to --dipole-lats points (sites always use the WGS84 ellipsoid)")
    t_all = time.perf_counter()
    base = {"dR_GV": args.base_dR or args.dR_levels[2], "rtol": args.base_rtol or args.rtol_levels[1],
            "s_max_a": args.base_smax or args.smax_levels[1], "max_step_a": args.base_maxstep}
    levels = {"dR_GV": args.dR_levels, "rtol": args.rtol_levels, "s_max_a": args.smax_levels}
    if args.maxstep_levels:
        levels["max_step_a"] = args.maxstep_levels

    igrf = IGRFField(args.epoch)
    points = []
    if args.dipole_lats:
        g10, g11, h11 = igrf.g10_g11_h11_nT
        dip = DipoleField(np.array([0.0, 0.0, -1.0]), math.sqrt(g10**2 + g11**2 + h11**2) * 1e-9)
        M, r0 = dipole_M_GV(g10, g11, h11), 1.0 + 20.0 / A_REF_KM
        for lat in args.dipole_lats:
            lam = math.radians(lat)
            up = np.array([math.cos(lam), 0.0, math.sin(lam)])
            points.append((f"dipole_lat{lat:g}", dip, r0 * up, up, float(stormer_vertical_GV(lat, r0, M)),
                           "none" if args.no_solid_earth else "sphere"))
    for k in args.sites:
        s = load_site(k)
        x0 = geodetic_to_cartesian_a(s.lat_deg, s.lon_deg, 20.0)
        points.append((k, igrf, x0, geodetic_up_unit(s.lat_deg, s.lon_deg), stormer_at(igrf, x0), "ellipsoid"))

    run_dir = Path(args.runs_dir) / make_run_id("convergence")
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)
    rows, cache = [], {}
    for name, field, x0, up, R_S, earth in points:
        for par, levs in levels.items():
            for li, val in enumerate(levs):
                cfg = dict(base, **{par: val})
                key = (name, cfg["dR_GV"], cfg["rtol"], cfg["s_max_a"], cfg["max_step_a"])
                if key not in cache:
                    t0 = time.perf_counter()
                    sc = scan_rigidity(field, x0, up, START_FACTOR * R_S, dR_GV=cfg["dR_GV"], forbidden_run_GV=args.forbidden_run,
                                       n_workers=args.n_workers, rtol=cfg["rtol"], atol=cfg["rtol"] * 1e-2,
                                       s_max_a=cfg["s_max_a"], earth=earth,
                                       max_step_a=cfg["max_step_a"])
                    cache[key] = (cutoffs(sc), len(sc.fates), sc.n_trapped, time.perf_counter() - t0)
                c, n, nt, wt = cache[key]
                margin = START_FACTOR * R_S - c["R_U_GV"]   # start of the scan minus R_U (NOTES.md, "Margen de inicio")
                if margin < args.forbidden_run:
                    print(f"WARNING start margin {margin:.3f} GV < forbidden run {args.forbidden_run:g} GV at {name} "
                          f"{par}={val:g}", file=sys.stderr, flush=True)
                rows.append({"point": name, "parameter": par, "level": li, **cfg, "R_S_GV": R_S, **c,
                             "n_traced": n, "n_trapped": nt, "wall_time_s": wt, "start_margin_GV": margin})
                print(f"{name} {par}={val:g}: R_U={c['R_U_GV']:.4f} R_L={c['R_L_GV']:.4f} R_C={c['R_C_GV']:.4f} "
                      f"({wt:.0f} s)", file=sys.stderr, flush=True)
    with open(run_dir / "convergence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})

    md = ["# Convergence table (no verdict; docs/rigor.md)", "",
          f"Base: dR = {base['dR_GV']} GV, rtol = {base['rtol']:g} (atol = rtol·1e-2), s_max = {base['s_max_a']:g} a, "
          f"max_step = {base['max_step_a']:g} a", ""]
    for name, *_ in points:
        for par, levs in levels.items():
            sub = [r for r in rows if r["point"] == name and r["parameter"] == par]
            md += [f"## {name} — {par}", "", "| level | value | R_U | R_L | R_C | ΔR_C vs previous |", "|---|---|---|---|---|---|"]
            for i, r in enumerate(sub):
                d = "" if i == 0 else f"{r['R_C_GV'] - sub[i - 1]['R_C_GV']:+.4f}"
                md.append(f"| {i} | {r[par]:g} | {r['R_U_GV']:.4f} | {r['R_L_GV']:.4f} | {r['R_C_GV']:.4f} | {d} |")
            f1, f2, f3 = (r["R_C_GV"] for r in sub)
            if par == "s_max_a":       # a path-length cap, not a discretisation step: no convergence order
                md += ["", "Observed order of R_C: not applicable (s_max is a path-length cap, not a step size)", ""]
                continue
            ratio = levs[0] / levs[1]
            p = (math.log(abs(f1 - f2) / abs(f2 - f3)) / math.log(ratio)
                 if abs(f2 - f3) > 0 and abs(f1 - f2) > 0 and ratio > 0 and ratio != 1 else None)
            md += ["", f"Observed order of R_C (level ratio {ratio:g}): {'undefined (zero delta)' if p is None else f'{p:.2f}'}", ""]
    (run_dir / "convergence.md").write_text("\n".join(md) + "\n")
    tr = {k: v.default for k, v in inspect.signature(trace).parameters.items()}
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
                   physics={"field_model": "axial dipole (B0 of IGRF-14) / IGRF-14", "field_epoch": args.epoch,
                            "rigidity_step_GV": args.dR_levels, "integrator": "solve_ivp DOP853",
                            "step_control": {"rtol": args.rtol_levels, "atol": "rtol*1e-2",
                                             "max_step_a": args.maxstep_levels or args.base_maxstep},
                            "r_escape_a": tr["r_escape_a"], "crash_alt_km": tr["crash_alt_km"],
                            "escape_criterion": f"r >= {tr['r_escape_a']:g} a (cutoff.tracer.trace default)",
                            "forbidden_criterion": f"crash below {tr['crash_alt_km']:g} km (earth_model) or s > s_max",
                            "s_max_a": args.smax_levels, "base": base, "zenith_deg": 0.0, "azimuth_deg": None,
                            "points": [p[0] for p in points],
                            "earth_model": {p[0]: p[5] for p in points}},
                   outputs=["convergence.csv", "convergence.md"],
                   inputs=[resolve_sites_path(), Path(igrf.shc_path)], wall_time_s=time.perf_counter() - t_all,
                   start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
