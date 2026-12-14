"""Phase 1: vertical Störmer cutoff at a site for one or more IGRF-14 epochs.

Centred dipole from (g10, g11, h11) of IGRF at each epoch; R_S evaluated at the trace start point
(start_alt_km of geodetic altitude above the WGS84 ellipsoid, at the site's
latitude and longitude; the site altitude alt_m does not enter), consistent with the phase-2 tracer (docs/NOTES.md).

Usage: python scripts/phase1_stormer_site.py --site usfq_cumbaya --epochs 2025.0 2027.0 [--runs-dir runs]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from cutoff.coords import geodetic_to_cartesian_a
from cutoff.field import IGRFField
from cutoff.sites import load_site, resolve_sites_path
from cutoff.stormer import dipole_axis_unit, dipole_M_GV, geomagnetic_latitude_deg, stormer_vertical_GV
from provenance import make_run_id, write_manifest

COLUMNS = ["site", "epoch_year", "g10_nT", "g11_nT", "h11_nT", "M_GV", "lat_m_deg", "r_a", "start_alt_km",
           "R_S_vertical_GV"]


def stormer_row(site, epoch_year: float, start_alt_km: float) -> dict:
    field = IGRFField(epoch_year)
    g10, g11, h11 = field.g10_g11_h11_nT
    x = geodetic_to_cartesian_a(site.lat_deg, site.lon_deg, start_alt_km)
    r_a = float(np.linalg.norm(x))
    lat_m = geomagnetic_latitude_deg(x / r_a, dipole_axis_unit(g10, g11, h11))
    M = dipole_M_GV(g10, g11, h11)
    return {"site": site.key, "epoch_year": epoch_year, "g10_nT": g10, "g11_nT": g11, "h11_nT": h11,
            "M_GV": M, "lat_m_deg": lat_m, "r_a": r_a, "start_alt_km": start_alt_km,
            "R_S_vertical_GV": float(stormer_vertical_GV(lat_m, r_a, M))}


def main(argv=None) -> Path:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", required=True)
    ap.add_argument("--epochs", type=float, nargs="+", required=True)
    ap.add_argument("--start-alt-km", type=float, default=20.0)
    ap.add_argument("--runs-dir", default="runs")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    site = load_site(args.site)
    rows = [stormer_row(site, e, args.start_alt_km) for e in args.epochs]
    run_dir = Path(args.runs_dir) / make_run_id("stormer-site")
    run_dir.mkdir(parents=True, exist_ok=True)
    with open(run_dir / "stormer_site.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    write_manifest(
        run_dir, command=" ".join([sys.executable, *sys.argv]), config=vars(args),
        physics={"field_model": "IGRF-14 centred dipole (degree 1)", "field_epoch": args.epochs,
                 "method": "Stormer vertical, Cooke1985 p. 330", "start_alt_km_geodetic": args.start_alt_km,
                 "zenith_deg": 0.0, "azimuth_deg": None, "site": site.key, "site_source": site.source,
                 "site_coords": {"lat_deg": site.lat_deg, "lon_deg": site.lon_deg, "alt_m": site.alt_m}},
        outputs=["stormer_site.csv"], inputs=[resolve_sites_path(), Path(IGRFField(args.epochs[0]).shc_path)],
        wall_time_s=time.perf_counter() - t0)
    return run_dir


if __name__ == "__main__":
    print(main())
