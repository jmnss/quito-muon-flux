"""Directional cutoffs at a site with IGRF-14 truncated at degree N (OTSO, "Custom Gauss" with our coefficients).

Question (abstract review, T8; docs/NOTES.md 2026-12-05): is the north–south field effect at the site a low-order
feature (N <= 2: dipole + quadrupole, which holds the first-order effect of a displaced dipole) or does it need
higher degrees? Gauss coefficients with n > N are set to zero; nothing else changes.

Setup identical to scripts/otso_directional.py (antiproton back-tracing, start and minimum altitude 20 km GDZ, 4RK,
1 % of gyration period, 200 000 steps, sphere 25 Re, no external field). Consistency checks fixed before running:
N = 1 vs ``dipole_ours`` and N = 13 vs ``igrf_ours`` of the reference sky map run, |Δ| <= 0.01 GV in every direction.

Runs in ``.venv-otso``::

  PYTHONPATH=src .venv-otso/bin/python scripts/otso_degree_truncation.py --degrees 1 2 3 4 6 13

Writes runs/<id>/{skymap_N<n>.csv, truncation.csv, summary.md, manifest.json}.
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

REF = "runs/20261204-0212_otso-skymap-fine-usfq_a09ed8b"
CHECK_TOL_GV = 0.01  # fixed before running (NOTES.md 2026-12-05): one rigidity step


def _key(z, a):
    return (float(z), float(a) % 360.0)


def read_skymap(path):
    """``{(Z, Az): R_C_GV}`` from an OTSO sky-map CSV (columns Zenith, Azimuth, 'Rc [GV]')."""
    with open(path) as fh:
        return {_key(r["Zenith"], r["Azimuth"]): float(r["Rc [GV]"]) for r in csv.DictReader(fh)}


def ns_difference(table, z):
    """ΔR_NS(Z) = R(Z, Az 0) − R(Z, Az 180)."""
    return table[(z, 0.0)] - table[(z, 180.0)]


def ns_fraction(dns_N, dns_1, dns_full):
    """Fraction of the N–S excess over the dipole recovered at degree N: (ΔN − Δ1)/(Δfull − Δ1)."""
    den = dns_full - dns_1
    if den == 0:
        raise ZeroDivisionError("full field and dipole give the same N–S difference")
    return (dns_N - dns_1) / den


def max_abs_diff(a, b):
    keys = sorted(set(a) & set(b))
    if set(a) != set(b):
        raise ValueError("direction sets differ")
    k = max(keys, key=lambda k: abs(a[k] - b[k]))
    return abs(a[k] - b[k]), k


def input_files(ref_run, epoch, coeffs):
    """Files hashed in the manifest: reference sky maps, site file and the Gauss coefficients given to OTSO."""
    from cutoff.field import IGRFField
    from cutoff.sites import resolve_sites_path
    return [ref_run / "otso_skymap_dipole_ours_dR0.01.csv", ref_run / "otso_skymap_igrf_ours_dR0.01.csv",
            resolve_sites_path(), Path(IGRFField(epoch, shc_path=coeffs).shc_path)]


def _run_otso(site, epoch, N, args):
    import OTSO
    from otso_crosscheck import custom_gauss_lists, lon_pm180
    g, h, Nf = custom_gauss_lists(epoch, args.coeffs, max_degree=N)
    res = OTSO.skymap(
        Stations=[], customlocations=[[site.key, site.lat_deg, lon_pm180(site.lon_deg)]],
        datetime_params={"year": int(epoch), "month": 1, "day": 1, "hour": 0, "minute": 0, "second": 0},
        magfield_params={"externalmag": "NONE", "magnetopause": "Sphere", "spheresize": args.r_escape,
                         "internalmag": "Custom Gauss"},
        custom_field_params={"g": g, "h": h, "max_degree": Nf},
        integration_params={"intmodel": "4RK", "gyropercent": 1.0, "startaltitude": args.start_alt_km,
                            "minaltitude": args.start_alt_km, "maxdistance": 0, "maxsteps": args.maxsteps},
        particle_params={"Anum": 1, "anti": "YES"},
        rigidity_params={"startrigidity": args.R_start, "endrigidity": 0.0, "rigiditystep": args.dR,
                         "rigidityscan": "OFF"},
        coordinate_params={"inputcoord": "GDZ"},
        computation_params={"corenum": args.cores, "Verbose": False},
        skymap_params={"zenithstep": args.zenith_step, "minzenith": 0, "maxzenith": args.max_zenith,
                       "azimuthstep": args.azimuth_step, "minazimuth": 0, "maxazimuth": 360})
    return res[0][site.key], Nf


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="usfq_cumbaya")
    ap.add_argument("--epoch", type=float, default=2027.0)
    ap.add_argument("--coeffs", default=None)
    ap.add_argument("--degrees", type=int, nargs="+", default=[1, 2, 3, 4, 6, 13])
    ap.add_argument("--dR", type=float, default=0.01)
    ap.add_argument("--R-start", type=float, default=50.0)
    ap.add_argument("--zenith-step", type=float, default=15.0)
    ap.add_argument("--max-zenith", type=float, default=75.0)
    ap.add_argument("--azimuth-step", type=float, default=15.0)
    ap.add_argument("--start-alt-km", type=float, default=20.0)
    ap.add_argument("--r-escape", type=float, default=25.0)
    ap.add_argument("--maxsteps", type=int, default=200000)
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--ref-run", default=REF)
    ap.add_argument("--topic", default="otso-degree-truncation-usfq")
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t_all = time.perf_counter()
    from cutoff.sites import load_site
    from provenance import git_state, make_run_id, write_manifest
    site = load_site(args.site)
    if not hasattr(site, "key"):
        site.key = args.site
    run_dir = Path(args.runs_dir) / make_run_id(args.topic)
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run_dir {run_dir}", file=sys.stderr)
    start_state = git_state(exclude=run_dir)

    tables, timings, n_eff = {}, {}, {}
    for N in args.degrees:
        t0 = time.perf_counter()
        df, Nf = _run_otso(site, args.epoch, N, args)
        timings[N] = time.perf_counter() - t0
        n_eff[N] = Nf
        df.to_csv(run_dir / f"skymap_N{N}.csv", index=False)
        tables[N] = read_skymap(run_dir / f"skymap_N{N}.csv")
        print(f"N={N} (effective {Nf}): {timings[N]:.1f} s", file=sys.stderr, flush=True)

    ref = Path(args.ref_run)
    ref_dip = read_skymap(ref / "otso_skymap_dipole_ours_dR0.01.csv")
    ref_ig = read_skymap(ref / "otso_skymap_igrf_ours_dR0.01.csv")
    checks = {}
    if 1 in tables:
        checks["N1_vs_dipole_ours"] = max_abs_diff(tables[1], ref_dip)
    if 13 in tables:
        checks["N13_vs_igrf_ours"] = max_abs_diff(tables[13], ref_ig)
    checks_ok = all(v[0] <= CHECK_TOL_GV + 1e-9 for v in checks.values())

    dip = tables.get(1, ref_dip)
    full = tables.get(13, ref_ig)
    zs = sorted({k[0] for k in full if k[0] > 0})
    rows = []
    for N in args.degrees:
        t = tables[N]
        for z in zs:
            rel = {k[1]: t[k] / dip[k] - 1.0 for k in t if k[0] == z}
            az_max, az_min = max(rel, key=rel.get), min(rel, key=rel.get)
            dns = ns_difference(t, z)
            rows.append({"degree": N, "zenith_deg": z, "dR_NS_GV": dns,
                         "ns_fraction": ns_fraction(dns, ns_difference(dip, z), ns_difference(full, z)),
                         "field_max_rel": rel[az_max], "az_max": az_max,
                         "field_min_rel": rel[az_min], "az_min": az_min,
                         "max_abs_diff_vs_full_GV": max(abs(t[k] - full[k]) for k in t if k[0] == z)})
    with open(run_dir / "truncation.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    L = [f"# IGRF-14 truncated at degree N, OTSO, {args.site}, epoch {args.epoch}", "",
         f"Run `{run_dir.name}`. dR {args.dR:g} GV; Az step {args.azimuth_step:g}°. field effect = R_C(N)/R_C(N=1) − 1."
         " ns_fraction = (ΔR_NS(N) − ΔR_NS(1))/(ΔR_NS(13) − ΔR_NS(1)). Diagnostic, no verdict.", "",
         f"## Consistency checks (tolerance {CHECK_TOL_GV} GV, fixed before running): {'PASS' if checks_ok else 'FAIL'}", ""]
    for name, (d, k) in checks.items():
        L.append(f"- {name}: max |Δ| = {d:.3f} GV at {k}")
    L += ["", "| N | Z | ΔR_NS (GV) | fraction of N–S excess | field max (Az) | field min (Az) | max |R(N) − R(13)| (GV) |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['degree']} | {r['zenith_deg']:g} | {r['dR_NS_GV']:+.2f} | {r['ns_fraction']:.2f} | "
                 f"{100*r['field_max_rel']:+.1f} % ({r['az_max']:g}) | {100*r['field_min_rel']:+.1f} % ({r['az_min']:g}) | "
                 f"{r['max_abs_diff_vs_full_GV']:.2f} |")
    L += ["", "Timings (s): " + ", ".join(f"N={N}: {t:.0f}" for N, t in timings.items())]
    (run_dir / "summary.md").write_text("\n".join(L) + "\n")
    write_manifest(run_dir, command=" ".join([sys.executable] + sys.argv), config=vars(args),
                   physics={"definitions": "see module docstring", "site": args.site, "epoch": args.epoch,
                            "effective_degrees": n_eff, "checks_ok": checks_ok,
                            "checks": {k: [v[0], list(v[1])] for k, v in checks.items()}},
                   outputs=[f"skymap_N{N}.csv" for N in args.degrees] + ["truncation.csv", "summary.md"],
                   inputs=input_files(ref, args.epoch, args.coeffs),
                   wall_time_s=time.perf_counter() - t_all, start_state=start_state,
                   status="ok" if checks_ok else "checks_failed")
    print("\n".join(L))
    return run_dir


if __name__ == "__main__":
    main()
