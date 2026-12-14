"""Independent cross-check of vertical cutoffs with OTSO (PyPI ``OTSO``; Larsen, Mishev & Usoskin 2023, JGR Space
Physics 128, e2022JA031061 — citation as printed by OTSO, NEEDS_REFERENCE: check in the paper). Diagnostic only.

Runs in ``.venv-otso`` (OTSO and its dependencies are kept out of the production ``.venv``)::

  PYTHONPATH=src .venv-otso/bin/python scripts/otso_crosscheck.py --grid refs/smartshea2019_table1b_ecuador.csv \
      --coeffs refs/igrf12/igrf12coeffs.txt --epochs 2015.0 --intmodel 4RK --topic otso-2b

Setup, chosen to match scripts/cutoff_points.py and SmartShea2019 p. 2 (docs/NOTES.md, "Criterios de trayectoria"):
vertical cutoff, antiproton back-tracing, start and minimum altitude 20 km geodetic (GDZ), no external field,
spherical outer boundary of 25 Re, at most 200 000 steps (then forbidden), full rigidity scan (no adaptive window).
Internal field: ``--internal "Custom Gauss"`` passes the coefficients read by OUR reader (``cutoff.field.IGRFField``)
in OTSO's order g(0,0), g(1,0), g(1,1), g(2,0), ... (OTSO/_core/utils/igrf_utils.py, create_custom_coefficient_arrays);
``--internal IGRF`` uses OTSO's own coefficient table (independent of our reader).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def custom_gauss_lists(epoch_year, coeffs_path, max_degree=13):
    """(g, h, N): Schmidt semi-normalised coefficients in nT, index n(n+1)/2 + m, with g(0,0) = h(n,0) = 0."""
    from cutoff.field import IGRFField
    f = IGRFField(epoch_year, shc_path=coeffs_path, max_degree=max_degree)
    N = f.max_degree
    g, h = [], []
    for n in range(N + 1):
        for m in range(n + 1):
            g.append(float(f._g[n][m]) if n >= 1 else 0.0)
            h.append(float(f._h[n][m]) if n >= 1 and m >= 1 else 0.0)
    return g, h, N


def lon_pm180(lon_deg):
    """Longitude east in (−180, 180]."""
    lon = ((float(lon_deg) + 180.0) % 360.0) - 180.0
    return 180.0 if lon == -180.0 else lon


COLUMNS = ["point", "lat_deg", "lon_deg", "epoch_year", "R_U_GV", "R_L_GV", "R_C_GV", "R_ref_GV", "delta_GV"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--sites", nargs="+")
    src.add_argument("--grid")
    ap.add_argument("--epochs", type=float, nargs="+", required=True)
    ap.add_argument("--coeffs", default=None, help="coefficient file for Custom Gauss; default IGRF14.shc")
    ap.add_argument("--internal", default="Custom Gauss", choices=["Custom Gauss", "IGRF"])
    ap.add_argument("--intmodel", default="4RK")
    ap.add_argument("--gyropercent", type=float, default=1.0)
    ap.add_argument("--start-alt-km", type=float, default=20.0)
    ap.add_argument("--r-escape", type=float, default=25.0)
    ap.add_argument("--maxsteps", type=int, default=200000)
    ap.add_argument("--R-start", type=float, default=20.0)
    ap.add_argument("--R-end", type=float, default=0.0)
    ap.add_argument("--dR", type=float, default=0.01)
    ap.add_argument("--external", default="NONE", choices=["NONE", "TSY89c"],
                    help="OTSO external model (phase 2c: TSY89c driven by --kp at --utc times)")
    ap.add_argument("--kp", type=float, nargs="+", default=None)
    ap.add_argument("--utc", nargs="+", default=None, help="UTC times, ISO (e.g. 2027-03-21T06:00)")
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--topic", default="otso")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t_all = time.perf_counter()

    import OTSO
    from OTSO import cutoff
    from cutoff.sites import load_site, resolve_sites_path
    from cutoff_points import read_grid
    from provenance import git_state, make_run_id, write_manifest

    if args.sites:
        points = [(k, load_site(k).lat_deg, load_site(k).lon_deg, None) for k in args.sites]
        inputs = [resolve_sites_path()]
    else:
        points = read_grid(args.grid)
        inputs = [Path(args.grid)]
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    rows, coeff_file = [], None
    import datetime as _dt
    if args.external == "NONE":
        cases = [(None, None)]
    else:
        if not args.kp or not args.utc:
            raise SystemExit("--external TSY89c needs --kp and --utc")
        cases = [(kp, _dt.datetime.fromisoformat(u)) for kp in args.kp for u in args.utc]
    for epoch, (kp, t_utc) in ((e, c) for e in args.epochs for c in cases):
        year = int(epoch)
        if abs(epoch - year) > 1e-9:
            raise ValueError("only whole-year epochs are supported")
        when = (t_utc if t_utc is not None else _dt.datetime(year, 1, 1))
        mag = {"internalmag": args.internal, "externalmag": args.external, "magnetopause": "Sphere",
               "spheresize": args.r_escape}
        custom = {}
        if args.internal == "Custom Gauss":
            g, h, N = custom_gauss_lists(epoch, args.coeffs)
            custom = {"g": g, "h": h, "max_degree": N}
            from cutoff.field import IGRFField
            coeff_file = IGRFField(epoch, shc_path=args.coeffs).shc_path
        res = cutoff(
            Stations=[],
            customlocations=[[p[0], p[1], lon_pm180(p[2])] for p in points],
            cutoff_comp="Vertical",
            datetime_params={"year": when.year, "month": when.month, "day": when.day, "hour": when.hour,
                             "minute": when.minute, "second": 0},
            geomagnetic_params=({} if kp is None else {"kp": kp}),
            magfield_params=mag, custom_field_params=custom,
            integration_params={"intmodel": args.intmodel, "gyropercent": args.gyropercent,
                                "startaltitude": args.start_alt_km, "minaltitude": args.start_alt_km,
                                "maxdistance": 0, "maxsteps": args.maxsteps},
            particle_params={"Anum": 1, "anti": "YES"},
            rigidity_params={"startrigidity": args.R_start, "endrigidity": args.R_end, "rigiditystep": args.dR,
                             "rigidityscan": "OFF"},
            coordinate_params={"inputcoord": "GDZ"},
            computation_params={"corenum": args.cores, "Verbose": False},
        )
        df, readme = res[0], res[-1]
        tag = f"{epoch}" if kp is None else f"{epoch}_kp{kp:g}_{when.strftime('%Y-%m-%dT%H%M')}"
        df.to_csv(run_dir / f"otso_raw_{tag}.csv")
        (run_dir / f"otso_readme_{tag}.txt").write_text(str(readme))
        for name0, lat, lon, ref in points:
            col = df[name0]
            name = name0 if kp is None else f"{name0}_kp{kp:g}_{when.strftime('%Y-%m-%dT%H%M')}"
            RU, RL, RC = float(col["Ru"]), float(col["Rl"]), float(col["Rc"])
            rows.append({"point": name, "lat_deg": lat, "lon_deg": lon, "epoch_year": epoch, "R_U_GV": RU,
                         "R_L_GV": RL, "R_C_GV": RC, "R_ref_GV": "" if ref is None else ref,
                         "delta_GV": "" if ref is None else RC - ref})
            print(f"{name} {epoch}: R_U={RU:.2f} R_L={RL:.2f} R_C={RC:.2f} ref={ref}", file=sys.stderr, flush=True)
    with open(run_dir / "otso_cutoffs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})

    write_manifest(
        run_dir, command=" ".join([sys.executable, *sys.argv]),
        config={**vars(args), "otso_version": getattr(OTSO, "__version__", None) or _otso_version()},
        physics={"field_model": (f"IGRF ({Path(coeff_file).name}) via OTSO Custom Gauss" if coeff_file
                                 else "OTSO internal IGRF table") + (", internal field only" if args.external == "NONE"
                                                                    else f", external {args.external} (Kp {args.kp})"),
                 "field_epoch": args.epochs, "rigidity_range_GV": [args.R_end, args.R_start],
                 "rigidity_step_GV": args.dR, "integrator": f"OTSO {args.intmodel}",
                 "step_control": f"adaptive, max {args.gyropercent} % of gyration period; max {args.maxsteps} steps",
                 "escape_criterion": f"sphere r = {args.r_escape} Re (OTSO magnetopause='Sphere')",
                 "forbidden_criterion": f"altitude < {args.start_alt_km} km (GDZ) or > {args.maxsteps} steps",
                 "scan": "full scan, rigidityscan='OFF'",
                 "start": f"{args.start_alt_km} km geodetic, vertical, antiproton back-traced",
                 "zenith_deg": 0.0, "azimuth_deg": None,
                 "points": [{"point": p[0], "lat_deg": p[1], "lon_deg": p[2], "R_ref_GV": p[3]} for p in points]},
        outputs=["otso_cutoffs.csv", "otso_raw_*.csv", "otso_readme_*.txt"],
        inputs=[*inputs, *([Path(coeff_file)] if coeff_file else [])],
        wall_time_s=time.perf_counter() - t_all,
        notes=("Diagnostic cross-check with an independent code (OTSO); not a validation gate." if args.external == "NONE"
               else "Reference of the phase 2c gate (config/gate_2c_otso_t89.yaml): code-to-code check."),
        start_state=start_state)
    return run_dir


def _otso_version():
    import importlib.metadata as md
    try:
        return md.version("OTSO")
    except md.PackageNotFoundError:
        return None


if __name__ == "__main__":
    print(main())
