"""Directional cutoffs at a site with OTSO (independent code): IGRF vs centred dipole, same code and method.

Purpose: check the north–south structure of the directional cutoffs of run 20261202-0909_cutoff-directions-usfq
(our tracer, IGRF-14, epoch 2027.0), and separate the field-model effect (IGRF vs dipole) from the method effect
(Störmer formula without solid Earth vs back-tracing with a 20 km floor). Diagnostic only; not a validation gate.

Runs in ``.venv-otso``::

  PYTHONPATH=src .venv-otso/bin/python scripts/otso_directional.py --site usfq_cumbaya --epoch 2027.0 \
      --dR 0.05 0.02 0.01 --topic otso-directional-usfq

Fields (all internal only, no external field, spherical boundary 25 Re):
- ``igrf_ours``   OTSO "Custom Gauss" with OUR coefficients (cutoff.field.IGRFField, IGRF14.shc), degree 13;
- ``dipole_ours`` the same coefficients truncated at degree 1 (centred dipole of the epoch = cutoff.field DipoleField);
- ``igrf_otso``   OTSO's own IGRF table (independent coefficient reader), date = 1 January of the epoch.
Setup as scripts/otso_crosscheck.py (docs/NOTES.md, "Criterios de trayectoria"): antiproton back-tracing, start and
minimum altitude 20 km geodetic, 4RK, max 1 % of gyration period per step, at most 200 000 steps, full rigidity scan.
Azimuth convention of OTSO (arrival-from, clockwise from geographic north) checked in a dipole: Az = 90 gives the
highest cutoff (positive particles from the east), as in Störmer; reported in the summary.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

FIELDS = ("igrf_ours", "dipole_ours", "igrf_otso")


def gauss_lists(epoch_year, coeffs_path, max_degree=13):
    """(g, h, N) in OTSO order (index n(n+1)/2 + m, nT); reuses scripts/otso_crosscheck.custom_gauss_lists."""
    from otso_crosscheck import custom_gauss_lists
    return custom_gauss_lists(epoch_year, coeffs_path, max_degree=max_degree)


def axis_differences(table, zenith_deg):
    """N–S = R(Az 0) − R(Az 180) and E–W = R(Az 90) − R(Az 270) at one zenith; ``table[(Z, Az)] = R_GV``."""
    z = float(zenith_deg)
    return {"NS_GV": table[(z, 0.0)] - table[(z, 180.0)], "EW_GV": table[(z, 90.0)] - table[(z, 270.0)]}


def _read_table(path, z_col, a_col, r_col):
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            if row.get(z_col, "") == "":
                continue
            out[(float(row[z_col]), float(row[a_col]) % 360.0)] = float(row[r_col])
    return out


def _run_otso(site, epoch, field, dR, args):
    import OTSO
    year = int(epoch)
    if abs(epoch - year) > 1e-9:
        raise ValueError("only whole-year epochs: igrf_otso would use 1 January of int(epoch)")
    mag = {"externalmag": "NONE", "magnetopause": "Sphere", "spheresize": args.r_escape}
    custom = {}
    if field == "igrf_otso":
        mag["internalmag"] = "IGRF"
    else:
        g, h, N = gauss_lists(epoch, args.coeffs, max_degree=(1 if field == "dipole_ours" else 13))
        mag["internalmag"] = "Custom Gauss"
        custom = {"g": g, "h": h, "max_degree": N}
    from otso_crosscheck import lon_pm180
    res = OTSO.skymap(
        Stations=[], customlocations=[[site.key, site.lat_deg, lon_pm180(site.lon_deg)]],
        datetime_params={"year": year, "month": 1, "day": 1, "hour": 0, "minute": 0, "second": 0},
        magfield_params=mag, custom_field_params=custom,
        integration_params={"intmodel": "4RK", "gyropercent": 1.0, "startaltitude": args.start_alt_km,
                            "minaltitude": (args.start_alt_km if args.min_alt_km is None else args.min_alt_km), "maxdistance": 0, "maxsteps": args.maxsteps},
        particle_params={"Anum": 1, "anti": "YES"},
        rigidity_params={"startrigidity": args.R_start, "endrigidity": 0.0, "rigiditystep": dR,
                         "rigidityscan": "OFF"},
        coordinate_params={"inputcoord": "GDZ"},
        computation_params={"corenum": args.cores, "Verbose": False},
        skymap_params={"zenithstep": args.zenith_step, "minzenith": 0, "maxzenith": args.max_zenith,
                       "azimuthstep": args.azimuth_step, "minazimuth": 0, "maxazimuth": 360})
    df = res[0][site.key]
    return df, str(res[-1])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--coeffs", default=None)
    ap.add_argument("--dR", type=float, nargs="+", default=[0.05, 0.02, 0.01])
    ap.add_argument("--R-start", type=float, default=40.0)
    ap.add_argument("--zenith-step", type=float, default=15.0)
    ap.add_argument("--max-zenith", type=float, default=60.0)
    ap.add_argument("--azimuth-step", type=float, default=45.0)
    ap.add_argument("--start-alt-km", type=float, default=20.0)
    ap.add_argument("--min-alt-km", type=float, default=None,
                    help="forbidden (re-entry) altitude; default = --start-alt-km")
    ap.add_argument("--r-escape", type=float, default=25.0)
    ap.add_argument("--maxsteps", type=int, default=200000)
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--ours", default="runs/20261202-0909_cutoff-directions-usfq_181c951/cutoffs.csv")
    ap.add_argument("--stormer", default="runs/20261203-2032_feasibility-ew_c438571/stormer_vs_igrf.csv")
    ap.add_argument("--topic", default="otso-directional")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t_all = time.perf_counter()

    from cutoff.sites import load_site, resolve_sites_path
    from provenance import git_state, make_run_id, write_manifest
    site = load_site(args.site)
    if not hasattr(site, "key"):
        site.key = args.site
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    tables, timings = {}, {}
    for field in FIELDS:
        for dR in args.dR:
            t0 = time.perf_counter()
            df, readme = _run_otso(site, args.epoch, field, dR, args)
            timings[f"{field}_dR{dR:g}"] = time.perf_counter() - t0
            tag = f"{field}_dR{dR:g}"
            df.to_csv(run_dir / f"otso_skymap_{tag}.csv", index=False)
            (run_dir / f"otso_readme_{tag}.txt").write_text(readme)
            tables[(field, dR)] = {(float(r["Zenith"]), float(r["Azimuth"]) % 360.0):
                                   (float(r["Ru [GV]"]), float(r["Rc [GV]"]), float(r["Rl [GV]"]))
                                   for _, r in df.iterrows()}
            print(f"{tag}: {timings[tag]:.1f} s", file=sys.stderr, flush=True)

    ours = _read_table(args.ours, "zenith_deg", "azimuth_deg", "R_C_GV")
    stormer = _read_table(args.stormer, "zenith_deg", "azimuth_deg", "R_Stormer_GV")
    dR_fine = min(args.dR)
    keys = sorted(ours)
    cols = ["zenith_deg", "azimuth_deg", "R_C_ours_IGRF_GV", "R_Stormer_formula_GV"]
    for field in FIELDS:
        for dR in sorted(args.dR, reverse=True):
            cols += [f"R_C_{field}_dR{dR:g}_GV"]
        cols += [f"R_U_{field}_GV", f"R_L_{field}_GV"]
    with open(run_dir / "compare.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for k in keys:
            row = [k[0], k[1], ours[k], stormer.get(k, "")]
            for field in FIELDS:
                for dR in sorted(args.dR, reverse=True):
                    row.append(tables[(field, dR)][k][1])
                ru, _, rl = tables[(field, dR_fine)][k]
                row += [ru, rl]
            w.writerow([repr(v) if isinstance(v, float) else v for v in row])

    zeniths = sorted({k[0] for k in keys if k[0] > 0})
    lines = [f"# OTSO directional cutoffs, {args.site}, epoch {args.epoch}", "",
             f"Run `{run_dir.name}`. R_C in GV; OTSO at dR = {dR_fine:g} GV unless stated. Diagnostic, no verdict.", "",
             "## Azimuth convention check (dipole_ours, Z = max)", ""]
    zmax = max(zeniths)
    dip = {k: v[1] for k, v in tables[("dipole_ours", dR_fine)].items()}
    lines.append(f"R_C(Az 90) = {dip[(zmax, 90.0)]:.2f}, R_C(Az 270) = {dip[(zmax, 270.0)]:.2f}; "
                 f"Störmer formula: {stormer.get((zmax, 90.0), float('nan')):.2f}, "
                 f"{stormer.get((zmax, 270.0), float('nan')):.2f}.")
    lines += ["", "## N–S = R(Az 0) − R(Az 180) and E–W = R(Az 90) − R(Az 270), GV", "",
              "| Z | ours IGRF N–S | OTSO igrf_ours N–S | OTSO igrf_otso N–S | OTSO dipole N–S | Störmer N–S |"
              " ours IGRF E–W | OTSO igrf_ours E–W | OTSO dipole E–W | Störmer E–W |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for z in zeniths:
        d_o = axis_differences(ours, z)
        d_i = axis_differences({k: v[1] for k, v in tables[("igrf_ours", dR_fine)].items()}, z)
        d_io = axis_differences({k: v[1] for k, v in tables[("igrf_otso", dR_fine)].items()}, z)
        d_d = axis_differences(dip, z)
        d_s = axis_differences(stormer, z)
        lines.append(f"| {z:g} | {d_o['NS_GV']:+.2f} | {d_i['NS_GV']:+.2f} | {d_io['NS_GV']:+.2f} | {d_d['NS_GV']:+.2f}"
                     f" | {d_s['NS_GV']:+.2f} | {d_o['EW_GV']:+.2f} | {d_i['EW_GV']:+.2f} | {d_d['EW_GV']:+.2f}"
                     f" | {d_s['EW_GV']:+.2f} |")
    lines += ["", "## Max |ours IGRF − OTSO igrf_ours| over directions, by OTSO dR", ""]
    if args.start_alt_km != 20.0 or (args.min_alt_km not in (None, 20.0)):
        lines.append(f"- WARNING: OTSO here starts at {args.start_alt_km} km (re-entry {args.min_alt_km}); "
                     "'ours' is the 20 km run, so this is not a like-for-like comparison.")
    for dR in sorted(args.dR, reverse=True):
        dmax = max(abs(ours[k] - tables[("igrf_ours", dR)][k][1]) for k in keys)
        lines.append(f"- dR = {dR:g} GV: {dmax:.3f} GV")
    lines += ["", f"Timings (s): {', '.join(f'{k} {v:.1f}' for k, v in timings.items())}"]
    (run_dir / "summary.md").write_text("\n".join(lines) + "\n")

    import importlib.metadata as md
    from cutoff.field import IGRFField
    write_manifest(
        run_dir, command=" ".join([sys.executable, *sys.argv]),
        config={**vars(args), "otso_version": md.version("OTSO")},
        physics={"fields": list(FIELDS), "field_epoch": args.epoch, "external": "none",
                 "rigidity_range_GV": [0.0, args.R_start], "rigidity_steps_GV": args.dR,
                 "integrator": "OTSO 4RK, max 1 % gyration period", "escape_criterion": f"sphere {args.r_escape} Re",
                 "forbidden_criterion": f"altitude < {args.start_alt_km if args.min_alt_km is None else args.min_alt_km} km "
                                        f"(GDZ) or > {args.maxsteps} steps",
                 "start": f"{args.start_alt_km} km geodetic, antiproton back-traced",
                 "directions": f"Z 0..{args.max_zenith} step {args.zenith_step}, Az step {args.azimuth_step}",
                 "site": {"key": args.site, "lat_deg": site.lat_deg, "lon_deg": site.lon_deg}},
        outputs=["compare.csv", "summary.md", "otso_skymap_*.csv", "otso_readme_*.txt"],
        inputs=[resolve_sites_path(), Path(args.ours), Path(args.stormer), Path(IGRFField(args.epoch).shc_path)],
        wall_time_s=time.perf_counter() - t_all,
        notes="Diagnostic cross-check with an independent code (OTSO); separates field model from method.",
        start_state=start_state)
    return run_dir


if __name__ == "__main__":
    print(main())
