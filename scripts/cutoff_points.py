"""Vertical cutoff rigidities (R_U, R_L, R_C) by back-tracing in IGRF at sites or at reference grid points.

For each point and epoch: start at ``start_alt_km`` of geodetic altitude above WGS84 at the point's latitude and
longitude, direction = ellipsoid normal (outward), proton back-traced (charge −1); descending scan from
1.5 × R_S (Störmer of the epoch's centred dipole at the start point) with step dR, until ``forbidden_run`` GV of
consecutive forbidden trajectories (docs/NOTES.md: "Criterios de trayectoria", "Barrido en rigidez").

Points: ``--sites key ...`` (config/sites.yaml) or ``--grid file.csv`` with columns lat_deg, lon_E_deg[, R_C_GV]
(a reference value, e.g. refs/smartshea2019_table1b_ecuador.csv; then R_ref_GV and delta_GV are written).

Usage:
  python scripts/cutoff_points.py --sites usfq_cumbaya --epochs 2025.0 2027.0 --n-workers 8
  python scripts/cutoff_points.py --grid refs/smartshea2019_table1b_ecuador.csv \
         --coeffs refs/igrf12/igrf12coeffs.txt --epochs 2015.0 --n-workers 8
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.coords import arrival_direction_unit, geodetic_to_cartesian_a, geodetic_up_unit
from cutoff.constants import A_REF_KM
from cutoff.field import IGRFField
from cutoff.scan import FORBIDDEN_RUN_GV, cutoffs, save_scan_csv, scan_rigidity
from cutoff.sites import load_site, resolve_sites_path
from cutoff.stormer import (dipole_axis_unit, dipole_M_GV, geomagnetic_latitude_deg, stormer_at_direction_GV,
                            stormer_vertical_GV)
from provenance import git_state, make_run_id, write_manifest

COLUMNS = ["point", "lat_deg", "lon_deg", "epoch_year", "R_S_GV", "R_start_GV", "R_U_GV", "R_L_GV", "R_C_GV",
           "penumbra_width_GV", "n_traced", "n_trapped", "max_abs_u_drift", "R_ref_GV", "delta_GV", "wall_time_s",
           "zenith_deg", "azimuth_deg", "start_margin_GV", "external", "kp", "iopt", "utc", "tilt_deg"]
MAX_DEGREE = 13   # highest degree of the IGRF main field (default: no truncation)


def read_grid(path, lats=None):
    """Points of a grid file; with ``lats``, only the rows at those latitudes (each must exist)."""
    with open(path) as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    out = []
    for r in csv.DictReader(lines):
        lat, lon = float(r["lat_deg"]), float(r["lon_E_deg"])
        ref = float(r["R_C_GV"]) if r.get("R_C_GV") not in (None, "") else None
        out.append((f"grid_{r['lat_deg']}_{r['lon_E_deg']}", lat, lon, ref))
    if lats is not None:
        missing = sorted({float(v) for v in lats} - {p[1] for p in out})
        if missing:
            raise ValueError(f"no grid rows at latitudes {missing} in {path}")
        out = [p for p in out if p[1] in {float(v) for v in lats}]
    return out


def stormer_at(field, x_a):
    g10, g11, h11 = field.g10_g11_h11_nT
    r = float(np.linalg.norm(x_a))
    lat_m = geomagnetic_latitude_deg(x_a / r, dipole_axis_unit(g10, g11, h11))
    return float(stormer_vertical_GV(lat_m, r, dipole_M_GV(g10, g11, h11)))


def main(argv=None) -> Path:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--sites", nargs="+")
    src.add_argument("--grid")
    ap.add_argument("--grid-lats", type=float, nargs="+", default=None, help="with --grid: only rows at these latitudes")
    ap.add_argument("--epochs", type=float, nargs="+", required=True)
    ap.add_argument("--coeffs", default=None, help="coefficient file (.shc or igrfNNcoeffs.txt); default IGRF14.shc")
    ap.add_argument("--start-alt-km", type=float, default=20.0)
    ap.add_argument("--crash-alt-km", type=float, default=20.0,
                    help="geodetic altitude of the crash (re-entry) surface; must not exceed --start-alt-km")
    ap.add_argument("--start-factor", type=float, default=1.5)
    ap.add_argument("--start-radius-km", type=float, default=None,
                    help="start at this geocentric radius along the radial direction (latitude taken as geocentric; "
                         "SmartShea1999 450 km grids) instead of --start-alt-km along the ellipsoid normal")
    ap.add_argument("--directions", nargs="+", default=None, metavar="Z/Az",
                    help="arrival directions zenith/azimuth in deg (azimuth clockwise from geographic north, where the "
                         "particle comes FROM); default vertical only. Use a larger --start-factor for oblique ones.")
    ap.add_argument("--dR", type=float, default=0.01)
    ap.add_argument("--forbidden-run", type=float, default=FORBIDDEN_RUN_GV,
                    help="stop after this many GV of consecutive forbidden rigidities (docs/NOTES.md, 2026-12-07)")
    ap.add_argument("--strict-start-margin", action="store_true",
                    help="fail if the start is less than --forbidden-run GV above R_U (start possibly inside the "
                         "penumbra); by default the margin is recorded and warned")
    ap.add_argument("--rtol", type=float, default=1e-8)
    ap.add_argument("--atol", type=float, default=1e-10)
    ap.add_argument("--s-max", type=float, default=1000.0)
    ap.add_argument("--r-escape", type=float, default=25.0)
    ap.add_argument("--max-step", type=float, default=0.05, help="max integration step, units of a")
    ap.add_argument("--external", default="none", choices=["none", "T89"],
                    help="external field (phase 2c): T89 = Tsyganenko T89c (geopack.t89) added to IGRF")
    ap.add_argument("--internal", default="igrf", choices=["igrf", "dipole", "eccentric"],
                    help="internal field: igrf (default), the epoch's centred dipole (IGRF truncated at degree 1, "
                         "cutoff.field.DipoleField) or its Schmidt eccentric dipole (first eight Gauss coefficients, "
                         "cutoff.field.EccentricDipoleField); same tracing method; diagnostic of the field-model effect")
    ap.add_argument("--max-degree", type=int, default=None,
                    help="truncate IGRF at this spherical-harmonic degree (1 to 13; default 13, the whole model)")
    ap.add_argument("--earth", default="ellipsoid", choices=["ellipsoid", "none"],
                    help="solid Earth: WGS84 ellipsoid with crash surface (default) or none (only with --internal "
                         "dipole; approved phase-2a criterion, diagnostic of the method effect)")
    ap.add_argument("--kp", type=float, nargs="+", default=None, help="Kp values for --external T89")
    ap.add_argument("--utc", nargs="+", default=None, help="UTC times (ISO, e.g. 2027-03-21T06:00) for --external T89")
    ap.add_argument("--n-workers", type=int, default=8)
    ap.add_argument("--topic", default=None)
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    if args.crash_alt_km > args.start_alt_km:
        ap.error("--crash-alt-km must not exceed --start-alt-km (the start would lie below the crash surface)")
    if args.grid_lats is not None and not args.grid:
        ap.error("--grid-lats only applies with --grid")
    t_all = time.perf_counter()
    directions = [tuple(float(v) for v in d.split("/")) for d in args.directions] if args.directions else [(0.0, 0.0)]
    if any(len(d) != 2 or not 0 <= d[0] < 90 for d in directions):
        ap.error("--directions entries must be Z/Az with 0 <= Z < 90")
    if args.start_radius_km is not None and directions != [(0.0, 0.0)]:
        ap.error("--start-radius-km supports only the vertical (radial) direction")
    if any(d[0] == 0 and d[1] != 0 for d in directions):
        ap.error("--directions: the vertical direction is written 0/0 (Z = 0 with Az != 0 would reuse its name)")

    if args.earth == "none" and args.internal != "dipole":
        ap.error("--earth none is only supported with --internal dipole")
    if args.internal != "igrf" and args.external != "none":
        ap.error(f"--internal {args.internal} is only supported without an external field")
    if args.max_degree is not None:
        if args.internal != "igrf":
            ap.error(f"--max-degree cannot be combined with --internal {args.internal} (fixed degree by definition)")
        if args.external != "none":
            ap.error("--max-degree is only supported without an external field")
        if not 1 <= args.max_degree <= MAX_DEGREE:
            ap.error(f"--max-degree must be between 1 and {MAX_DEGREE}")
    max_degree = {"dipole": 1, "eccentric": 2}.get(args.internal, args.max_degree or MAX_DEGREE)   # of the traced internal field
    if args.external == "T89":
        if not args.kp or not args.utc:
            ap.error("--external T89 needs --kp and --utc")
        import datetime as _dt
        ext_cases = [(kp, _dt.datetime.fromisoformat(u)) for kp in args.kp for u in args.utc]
    else:
        if args.kp or args.utc:
            ap.error("--kp/--utc only apply with --external T89")
        ext_cases = [(None, None)]

    if args.sites:
        points = []
        for k in args.sites:
            s = load_site(k)
            points.append((k, s.lat_deg, s.lon_deg, None))
        inputs = [resolve_sites_path()]
    else:
        points = read_grid(args.grid, args.grid_lats)
        inputs = [Path(args.grid)]
    topic = args.topic or ("cutoff-sites" if args.sites else "cutoff-grid")
    run_dir = Path(args.runs_dir) / make_run_id(topic)
    (run_dir / "scans").mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    rows, coeff_path, ecc_offsets = [], None, {}
    for epoch in args.epochs:
        igrf = IGRFField(epoch, shc_path=args.coeffs, max_degree=args.max_degree or MAX_DEGREE)
        coeff_path = igrf.shc_path
        for (name0, lat, lon, ref), (kp, t_utc), (Z, Az) in (
                (p, e, d) for p in points for e in ext_cases for d in directions):
            t0 = time.perf_counter()
            if kp is None:
                field = (igrf if args.internal == "igrf" else
                         igrf.dipole() if args.internal == "dipole" else igrf.eccentric_dipole())
                if args.internal == "eccentric":
                    ecc_offsets[epoch] = [float(v) * A_REF_KM for v in field.offset_a]
                ext_info = {"external": "none", "kp": "", "iopt": "", "utc": "", "tilt_deg": ""}
            else:
                from cutoff.external import T89Field, kp_to_iopt   # lazy: .venv-otso imports read_grid from here
                field = T89Field(igrf, kp_to_iopt(kp), t_utc)
                ext_info = {"external": "T89c", "kp": kp, "iopt": field.iopt, "utc": t_utc.isoformat(),
                            "tilt_deg": float(np.degrees(field.psi_rad))}
                name0 = f"{name0}_kp{kp:g}_{t_utc.strftime('%Y-%m-%dT%H%M')}"
            name = name0 if Z == 0 else f"{name0}_Z{Z:g}_A{Az:g}"
            if args.start_radius_km is None:
                x0 = geodetic_to_cartesian_a(lat, lon, args.start_alt_km)
                up = geodetic_up_unit(lat, lon) if Z == 0 else arrival_direction_unit(lat, lon, Z, Az)
            else:
                if Z != 0:
                    ap.error("--start-radius-km supports only the vertical (radial) direction")
                la, lo = np.radians(lat), np.radians(lon)
                up = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
                x0 = up * (args.start_radius_km / A_REF_KM)
            R_S = stormer_at(igrf, x0)
            scan = scan_rigidity(field, x0, up, args.start_factor * R_S, dR_GV=args.dR,
                                 forbidden_run_GV=args.forbidden_run, n_workers=args.n_workers, rtol=args.rtol,
                                 atol=args.atol, s_max_a=args.s_max, r_escape_a=args.r_escape,
                                 crash_alt_km=args.crash_alt_km, earth=args.earth,
                                 max_step_a=args.max_step)
            save_scan_csv(scan, run_dir / "scans" / f"{name}_{epoch}.csv")
            c = cutoffs(scan, min_allowed_above_GV=args.forbidden_run if args.strict_start_margin else None)
            margin = float(scan.rigidities_GV[0]) - c["R_U_GV"]
            if margin < args.forbidden_run - 1e-9:
                print(f"WARNING start margin {margin:.3f} GV < {args.forbidden_run} GV at {name} {epoch}: the start may "
                      "lie inside the penumbra (R_U/R_C unreliable); raise --start-factor", file=sys.stderr, flush=True)
            row = {"point": name, "lat_deg": lat, "lon_deg": lon, "epoch_year": epoch,
                   "R_S_GV": R_S if Z == 0 else stormer_at_direction_GV(igrf.g10_g11_h11_nT, lat, lon,
                                                                        args.start_alt_km, Z, Az),
                   "R_start_GV": float(scan.rigidities_GV[0]), **c,
                   "penumbra_width_GV": c["R_U_GV"] - c["R_L_GV"], "n_traced": len(scan.fates),
                   "n_trapped": scan.n_trapped, "max_abs_u_drift": max(scan.max_abs_u_drift),
                   "R_ref_GV": "" if ref is None else ref,
                   "delta_GV": "" if ref is None else c["R_C_GV"] - ref,
                   "wall_time_s": time.perf_counter() - t0, "zenith_deg": Z, "azimuth_deg": Az,
                   "start_margin_GV": margin, **ext_info}
            rows.append(row)
            print(f"{name} {epoch}: R_S={row['R_S_GV']:.3f} R_U={c['R_U_GV']:.2f} R_L={c['R_L_GV']:.2f} "
                  f"R_C={c['R_C_GV']:.2f} ref={ref} trapped={scan.n_trapped} ({row['wall_time_s']:.0f} s)",
                  file=sys.stderr, flush=True)
            with open(run_dir / "cutoffs.csv", "w", newline="") as fh:     # rewritten after each point
                w = csv.DictWriter(fh, fieldnames=COLUMNS)
                w.writeheader()
                for r in rows:
                    w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})

    write_manifest(
        run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
        physics={"field_model": (f"IGRF ({Path(coeff_path).name})"
                                 + (f" truncated at degree {max_degree}" if max_degree < MAX_DEGREE else "")
                                 + ", internal field only" if args.external == "none" and args.internal == "igrf" else
                                 f"Schmidt eccentric dipole of IGRF ({Path(coeff_path).name}) at the epoch "
                                 "(LaundalRichmond2017 eqs 23-32; first eight Gauss coefficients), internal field only"
                                 if args.external == "none" and args.internal == "eccentric" else
                                 f"centred dipole of IGRF ({Path(coeff_path).name}) at the epoch (degree 1), internal "
                                 "field only" if args.external == "none" else
                                 f"IGRF ({Path(coeff_path).name}) + Tsyganenko T89c (geopack.t89, GSM from ERFA Sun "
                                 "and the IGRF dipole; cutoff.external)"),
                 "max_degree": max_degree,
                 **({"traced_field_degree": 1, "gauss_coefficients_max_degree": 2,
                     "max_degree_note": "eccentric: a degree-1 dipole displaced by the offset; the degree-2 Gauss "
                                        "coefficients only fix the offset (not the IGRF truncated at N = 2)"}
                    if args.internal == "eccentric" else {}),
                 "eccentric_offset_km": (next(iter(ecc_offsets.values())) if len(ecc_offsets) == 1 else ecc_offsets)
                 if ecc_offsets else None, "field_epoch": args.epochs, "external_kp": args.kp, "external_utc": args.utc,
                 "rigidity_range_GV": [None, None], "rigidity_step_GV": args.dR,
                 "integrator": "scipy solve_ivp DOP853 in arc length", "step_control":
                     f"rtol={args.rtol}, atol={args.atol}, max_step={args.max_step} a",
                 "escape_criterion": f"r >= {args.r_escape} a",
                 "forbidden_criterion": (f"geodetic altitude < {args.crash_alt_km} km after leaving, or s > {args.s_max} a"
                                         if args.earth == "ellipsoid" else
                                         f"no solid Earth (earth='none'); only s > {args.s_max} a"),
                 "scan": f"descending from {args.start_factor} x R_S until {args.forbidden_run} GV of forbidden",
                 "start": (f"{args.start_alt_km} km geodetic above WGS84, ellipsoid normal, proton back-traced"
                           if args.start_radius_km is None else
                           f"r = {args.start_radius_km} km geocentric, radial direction (latitude as geocentric), "
                           "proton back-traced"),
                 "zenith_deg": 0.0 if directions == [(0.0, 0.0)] else None, "azimuth_deg": None,
                 "directions_deg": [list(d) for d in directions],
                 "points": [{"point": p[0], "lat_deg": p[1], "lon_deg": p[2], "R_ref_GV": p[3]} for p in points]},
        outputs=["cutoffs.csv", "scans/"], inputs=[*inputs, Path(coeff_path)],
        wall_time_s=time.perf_counter() - t_all, start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
