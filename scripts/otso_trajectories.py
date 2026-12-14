"""Trajectory diagnostic (hypothesis only, no verdict): where do back-traced allowed trajectories from USFQ go, and
what |B| do they meet, for arrivals from N/E/S/W, IGRF-14 vs centred dipole (2027.0).

Runs in ``.venv-otso``::

  PYTHONPATH=src .venv-otso/bin/python scripts/otso_trajectories.py \
      --rc-table runs/20261203-2224_otso-directional-usfq_c7ae116/compare.csv --topic otso-trajectories-usfq

For each (field, Z, Az): rigidity = R_U(field, direction) + offset (default 0.5 GV, i.e. allowed, above the
penumbra; R_U from the OTSO directional run at dR 0.01). Same OTSO setup as scripts/otso_directional.py.
Outputs per trajectory: OTSO filter (1 = escaped), asymptotic direction, geocentric lat/lon of the points with
r < --r-max (default 2 Re), and the minimum |B| there (our cutoff.field evaluator, IGRF or its degree-1 dipole;
OTSO Re taken as a = 6371.2 km).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def geo_to_latlon(xyz):
    """Geocentric latitude, longitude (deg, −180..180] and radius of Cartesian GEO points (n, 3)."""
    p = np.atleast_2d(np.asarray(xyz, float))
    r = np.linalg.norm(p, axis=1)
    return np.degrees(np.arcsin(p[:, 2] / r)), np.degrees(np.arctan2(p[:, 1], p[:, 0])), r


def field_along(xyz_a, field, r_max=2.0):
    """|B| (nT) statistics along the points with r < r_max (positions in units of a)."""
    p = np.atleast_2d(np.asarray(xyz_a, float))
    r = np.linalg.norm(p, axis=1)
    sel = p[r < r_max]
    if len(sel) == 0:
        return {"n_points": 0, "min_B_nT": float("nan"), "lat_at_minB": float("nan"), "lon_at_minB": float("nan")}
    B = np.array([np.linalg.norm(field.B_T(x)) for x in sel]) * 1e9
    i = int(np.argmin(B))
    lat, lon, _ = geo_to_latlon(sel[i])
    return {"n_points": int(len(sel)), "min_B_nT": float(B[i]), "lat_at_minB": float(lat[0]),
            "lon_at_minB": float(lon[0])}


def anomaly_along(xyz_a, field_a, field_b, r_max=1.5):
    """min over points with r < r_max of |B_a| / |B_b| (e.g. IGRF / its dipole), with its location."""
    p = np.atleast_2d(np.asarray(xyz_a, float))
    sel = p[np.linalg.norm(p, axis=1) < r_max]
    if len(sel) == 0:
        return {"n_points": 0, "min_ratio": float("nan"), "lat_at_min_ratio": float("nan"),
                "lon_at_min_ratio": float("nan")}
    ratio = np.array([np.linalg.norm(field_a.B_T(x)) / np.linalg.norm(field_b.B_T(x)) for x in sel])
    i = int(np.argmin(ratio))
    lat, lon, _ = geo_to_latlon(sel[i])
    return {"n_points": int(len(sel)), "min_ratio": float(ratio[i]), "lat_at_min_ratio": float(lat[0]),
            "lon_at_min_ratio": float(lon[0])}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--rc-table", required=True, help="compare.csv of an otso_directional.py run (R_U per field)")
    ap.add_argument("--zenith", type=float, nargs="+", default=[45.0, 60.0])
    ap.add_argument("--azimuth", type=float, nargs="+", default=[0.0, 90.0, 135.0, 180.0, 225.0, 270.0])
    ap.add_argument("--offset-GV", type=float, default=0.5)
    ap.add_argument("--r-max", type=float, default=2.0)
    ap.add_argument("--r-anomaly", type=float, default=1.5,
                    help="radius (Re) below which |B_IGRF|/|B_dipole| is evaluated along the path")
    ap.add_argument("--topic", default="otso-trajectories")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    import OTSO
    from cutoff.field import IGRFField
    from cutoff.sites import load_site, resolve_sites_path
    from otso_crosscheck import custom_gauss_lists, lon_pm180
    from provenance import git_state, make_run_id, write_manifest
    site = load_site(args.site)
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    start_state = git_state(exclude=run_dir)
    ru = {}
    with open(args.rc_table) as fh:
        for r in csv.DictReader(fh):
            k = (float(r["zenith_deg"]), float(r["azimuth_deg"]) % 360.0)
            ru[("igrf_ours", k)] = float(r["R_U_igrf_ours_GV"])
            ru[("dipole_ours", k)] = float(r["R_U_dipole_ours_GV"])
    igrf = IGRFField(args.epoch)
    fields = {"igrf_ours": (igrf, 13), "dipole_ours": (igrf.dipole(), 1)}
    rows, traj_rows = [], []
    for fname, (fobj, deg) in fields.items():
        g, h, N = custom_gauss_lists(args.epoch, None, max_degree=deg)
        for z in args.zenith:
            for az in args.azimuth:
                R = ru[(fname, (z, az))] + args.offset_GV
                res = OTSO.trajectory(
                    Stations=[], customlocations=[[args.site, site.lat_deg, lon_pm180(site.lon_deg)]],
                    datetime_params={"year": int(args.epoch), "month": 1, "day": 1, "hour": 0, "minute": 0,
                                     "second": 0},
                    magfield_params={"internalmag": "Custom Gauss", "externalmag": "NONE", "magnetopause": "Sphere",
                                     "spheresize": 25},
                    custom_field_params={"g": g, "h": h, "max_degree": N},
                    integration_params={"intmodel": "4RK", "gyropercent": 1.0, "startaltitude": 20,
                                        "minaltitude": 20, "maxdistance": 0, "maxsteps": 200000},
                    particle_params={"Anum": 1, "anti": "YES", "zenith": z, "azimuth": az, "rigidity": R},
                    coordinate_params={"inputcoord": "GDZ", "coordsystem": "GEO"},
                    computation_params={"corenum": 1, "Verbose": False})
                d = res[0][0]
                tr = d["trajectory"]
                xyz = tr[["GEO_X [Re]", "GEO_Y [Re]", "GEO_Z [Re]"]].to_numpy()
                lat, lon, r = geo_to_latlon(xyz)
                info = field_along(xyz, fobj, args.r_max)
                an = anomaly_along(xyz, igrf, igrf.dipole(), args.r_anomaly)
                an = {"min_ratio_igrf_over_dipole": an["min_ratio"], "lat_at_min_ratio": an["lat_at_min_ratio"],
                      "lon_at_min_ratio": an["lon_at_min_ratio"]}
                near = r < args.r_max
                rows.append({"field": fname, "zenith_deg": z, "azimuth_deg": az, "rigidity_GV": R,
                             "filter": d["Filter"], "asym_lat_deg": d["Alat"], "asym_lon_deg": d["Along"],
                             "near_lat_min": float(lat[near].min()), "near_lat_max": float(lat[near].max()),
                             "near_lon_min": float(lon[near].min()), "near_lon_max": float(lon[near].max()), **info, **an})
                for i, (p, la, lo, rr) in enumerate(zip(xyz, lat, lon, r)):
                    traj_rows.append([fname, z, az, R, i, *p, la, lo, rr])
                print(f"{fname} Z{z:g} A{az:g} R={R:.2f}: filter {d['Filter']} minB {info['min_B_nT']:.0f} nT at "
                      f"({info['lat_at_minB']:.1f}, {info['lon_at_minB']:.1f})", file=sys.stderr, flush=True)
    with open(run_dir / "trajectories_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(run_dir / "trajectories_points.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "zenith_deg", "azimuth_deg", "rigidity_GV", "i", "x_Re", "y_Re", "z_Re", "lat_deg",
                    "lon_deg", "r_Re"])
        w.writerows(traj_rows)
    L = [f"# Trajectory diagnostic at {args.site} (hypothesis only)", "",
         f"Run `{run_dir.name}`. Rigidity = R_U + {args.offset_GV} GV; points with r < {args.r_max} Re.", "",
         "| field | Z | Az | R (GV) | filter | min |B_IGRF|/|B_dip| (r<r_anom) | at lat, lon | lat range | lon range |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['field']} | {r['zenith_deg']:g} | {r['azimuth_deg']:g} | {r['rigidity_GV']:.2f} | {r['filter']} |"
                 f" {r['min_ratio_igrf_over_dipole']:.3f} | {r['lat_at_min_ratio']:.1f}, {r['lon_at_min_ratio']:.1f} |"
                 f" {r['near_lat_min']:.1f}..{r['near_lat_max']:.1f} | {r['near_lon_min']:.1f}..{r['near_lon_max']:.1f} |")
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    import importlib.metadata as md
    write_manifest(run_dir, command=" ".join([sys.executable, *sys.argv]),
                   config={**vars(args), "otso_version": md.version("OTSO")},
                   physics={"fields": list(fields), "epoch": args.epoch, "external": "none",
                            "rigidity": f"R_U + {args.offset_GV} GV", "start": "20 km GDZ, antiproton back-traced"},
                   outputs=["trajectories_summary.csv", "trajectories_points.csv", "summary.md"],
                   inputs=[resolve_sites_path(), Path(args.rc_table), Path(igrf.shc_path)],
                   wall_time_s=time.perf_counter() - t0, notes="Diagnostic; hypothesis only.",
                   start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
